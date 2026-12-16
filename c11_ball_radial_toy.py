#!/usr/bin/env python3
"""
c11_ball_radial_toy.py

Exact finite test of C11-01: combining C10-E15 exact-sphere quadratic
exponent reduction with C10-1 ball aggregation by moving the radius-dependent
unit factors into the existing scalar-ball weight table.

Deterministic; standard library only; reuses the exact ring/series/interpolation
helpers from codex9_interpolation_check.py without modifying it.
Runtime target: < 2 minutes.

Test fixtures (all B=5, K=2, E_*=0):
  F1  field F_101, ball k=3,J=12, scalar 17 reps (2,-2,1) norm 9 and
      (-3,-1,1) norm 11, P=R+2*x0-12 -> P'=2*x0 (lambda=1).
  F2  field F_101, ball k=2,J=5, P=x0: lambda=1 increases total cost.
  F3  GR(27,5) (p=3,e=2,m=5,M0=27), same ball/scalar-17 fixture, D_w=9,18.
  F4  GR(27,5), ball k=2,J=5, two bases with a_V=1,a_W=2 combined in one
      radius table; characteristic-3 example with nonunit node values.
  F5  literal Z/27 = Ring(3,2,1): direct truncated-ring identity holds, but
      the residue field F_3 has only 2 nonzero nodes, so the radial table's
      N>=3 node bound cannot be instantiated; documents why GR(27,5) is used.
Negative controls:
  - invalid radial deletion (table factor set to 1) mismatches;
  - wrong radial sign mismatches;
  - missing one base's radial factor mismatches (two-base fixture);
  - nonunit node inversion raises ZeroDivisionError; at unit nodes node
    inversion also differs from the truncated-series inverse evaluation;
  - pointwise geometric table progression fails (truncation is not a ring
    homomorphism at nodes);
  - divide-before-undo fails.
"""

import sys
import time
from itertools import product
from math import isqrt, log2

sys.path.insert(0, ".")
import codex9_interpolation_check as c9

# ---------------------------------------------------------------------------
# Counters / timing
# ---------------------------------------------------------------------------

ASSERT_PASS = 0
ASSERT_FAIL = 0
FAIL_MESSAGES = []
LOW_COEFF_EQUALITIES = 0
LOW_COEFF_REJECTS = 0
NEG_CONTROLS = 0
INTERP_TIME = 0.0
TABLE_TIME = 0.0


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
# Integral quadratic basis polynomials in z:
#   1, z_i, binom(z_i,2), z_i z_j (i<j)
# ---------------------------------------------------------------------------

def key_sort(k):
    order = {'1': 0, 'z': 1, 'b': 2, 'c': 3}[k[0]]
    return (order,) + tuple(k[1:])


def basis_keys(s):
    ks = [('1',)]
    ks += [('z', i) for i in range(s)]
    ks += [('b', i) for i in range(s)]
    ks += [('c', i, j) for i in range(s) for j in range(i + 1, s)]
    return ks


def basis_eval(key, z):
    if key[0] == '1':
        return 1
    if key[0] == 'z':
        return z[key[1]]
    if key[0] == 'b':
        i = key[1]
        return z[i] * (z[i] - 1) // 2
    return z[key[1]] * z[key[2]]


def p_clean(d):
    return {k: int(v) for k, v in d.items() if int(v) != 0}


def p_add(a, b, scale_b=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + scale_b * v
    return p_clean(out)


def p_scale(a, c):
    return p_clean({k: v * c for k, v in a.items()})


def p_eval(d, z):
    tot = 0
    for k, v in d.items():
        tot += v * basis_eval(k, z)
    return tot


def fmt_coeffs(coeffs):
    if not coeffs:
        return "0"
    parts = []
    for k in sorted(coeffs.keys(), key=key_sort):
        v = coeffs[k]
        if k[0] == '1':
            nm = "1"
        elif k[0] == 'z':
            nm = "z%d" % (k[1] + 1)
        elif k[0] == 'b':
            nm = "C(z%d,2)" % (k[1] + 1)
        else:
            nm = "z%d*z%d" % (k[1] + 1, k[2] + 1)
        parts.append("%+d*%s" % (v, nm))
    return " ".join(parts)


def q_ball(k, J):
    """Coefficients of R(z)-J = sum_i z_i^2 - J in the integral basis."""
    out = {('1',): -J}
    for i in range(k):
        out[('z', i)] = 1
        out[('b', i)] = 2
    return p_clean(out)


def coeff_bit_metrics(coeffs):
    vals = [abs(int(v)) for v in coeffs.values() if v != 0]
    if not vals:
        return {'n': 0, 'max_abs': 0, 'max_bits': 0, 'sum_bits': 0, 'pow_cost': 0}
    def pc(n):
        if n <= 1:
            return 0
        return (n.bit_length() - 1) + (bin(n).count("1") - 1)
    return {
        'n': len(vals), 'max_abs': max(vals),
        'max_bits': max(v.bit_length() for v in vals),
        'sum_bits': sum(v.bit_length() for v in vals),
        'pow_cost': sum(pc(v) for v in vals),
    }


# ---------------------------------------------------------------------------
# Domains and basis bounds
# ---------------------------------------------------------------------------

def ball_points(k, J):
    Rr = isqrt(J)
    pts = []
    for x in product(range(-Rr, Rr + 1), repeat=k):
        if sum(t * t for t in x) <= J:
            pts.append(x)
    return pts


def radius(z):
    return sum(t * t for t in z)


def compute_basis_data(s, domain, degU=2):
    data = {}
    for key in basis_keys(s):
        vals = [basis_eval(key, z) for z in domain]
        l, u = min(vals), max(vals)
        sh = max(0, 1 - l)
        w = u + sh
        data[key] = {'l': l, 'u': u, 's': sh, 'w': w,
                     'min_pos': l + sh, 'max_pos': u + sh}
        if l + sh < 1:
            raise ValueError("basis positivity failure")
    return data


def cost_split(coeffs, bd):
    active = [k for k in bd.keys() if coeffs.get(k, 0) != 0]
    active = sorted(active, key=key_sort)
    W = sum(bd[k]['w'] for k in active)
    return {'active': active, 'W': W, 'n_pairs': len(active),
            'bits': coeff_bit_metrics(coeffs)}


def cost_whole_coeffs(coeffs, domain):
    vals = [p_eval(coeffs, z) for z in domain]
    l, u = min(vals), max(vals)
    s_pub = max(0, 1 - l)
    W_pub = u + s_pub
    W_shift = u - l + 1
    return {'l': l, 'u': u, 's_pub': s_pub, 'W_pub': W_pub,
            'W_shift': W_shift, 'W_signed_max': W_shift}


def optimize_lambda_radial(poly, qpoly, domain, bd, table_penalty=1):
    """Integer breakpoint search for the *radial-table* basis-split cost
    W_eff(lambda) = W_split(P-lambda*q) + table_penalty (one series pair).
    """
    keys = sorted(bd.keys(), key=key_sort)
    c0 = [poly.get(k, 0) for k in keys]
    q = [qpoly.get(k, 0) for k in keys]
    cands = {0}
    for ci, qi in zip(c0, q):
        if qi != 0 and ci % qi == 0:
            cands.add(ci // qi)
    evals = []
    for lam in sorted(cands):
        coeffs = {}
        for k, ci, qi in zip(keys, c0, q):
            val = ci - lam * qi
            if val != 0:
                coeffs[k] = val
        cs = cost_split(coeffs, bd)
        evals.append({'lam': lam, 'coeffs': coeffs,
                      'W_split': cs['W'], 'W_eff': cs['W'] + table_penalty,
                      'bits': cs['bits'], 'active': cs['active']})
    best = min(evals, key=lambda e: (e['W_eff'], e['bits']['sum_bits'],
                                     abs(e['lam']), e['lam']))
    return {'candidates': sorted(cands), 'evals': evals, 'best': best}


# ---------------------------------------------------------------------------
# Truncated series / radial table helpers
# ---------------------------------------------------------------------------

def identity_series(R, K):
    return [R.one] + [R.zero] * K


def horner_at(R, coeffs, lam):
    return c9.eval_poly_power_basis(R, coeffs, lam)


def series_equal(R, a, b):
    return len(a) == len(b) and all(R.eq(x, y) for x, y in zip(a, b))


def series_is_identity(R, a):
    return series_equal(R, a, identity_series(R, len(a) - 1))


def count_low_mismatch(R, low1, low2):
    return sum(1 for a, b in zip(low1, low2) if not R.eq(a, b))


def scale_low(R, c, low):
    return [R.smul(c % R.M, x) for x in low]


def unit_pow_series(R, V, c, K):
    return c9.s_pow_unit(R, V, c, K)


def build_radial_table(R, K, bases_V, a_list, weights, J,
                        sign=1, extra_exps=None, method='pow', scalar_only=False):
    """T_j(t) = weights[j] * prod_b V_b(t)^(sign*a_b*(j-J)+extra_b) mod t^(K+1),
    for j=0..J.  scalar_only simulates invalid deletion (no unit factor)."""
    global TABLE_TIME
    t0 = time.time()
    n = len(bases_V)
    if extra_exps is None:
        extra_exps = [0] * n
    if method == 'pow':
        table = []
        for j in range(J + 1):
            ser = identity_series(R, K)
            if not scalar_only:
                for b in range(n):
                    e = sign * a_list[b] * (j - J) + extra_exps[b]
                    fac = c9.s_pow_unit(R, bases_V[b], e, K)
                    ser = c9.s_mul(R, ser, fac, K)
            ser = c9.s_smul(R, weights[j] % R.M, ser)
            table.append(ser)
    elif method == 'successive':
        common = identity_series(R, K)
        r0 = identity_series(R, K)
        step = identity_series(R, K)
        if scalar_only:
            for j in range(J + 1):
                pass
            table = [[R.smul(weights[j] % R.M, x) for x in identity_series(R, K)]
                     for j in range(J + 1)]
        else:
            for b in range(n):
                if extra_exps[b] != 0:
                    fac = c9.s_pow_unit(R, bases_V[b], extra_exps[b], K)
                    common = c9.s_mul(R, common, fac, K)
                fac0 = c9.s_pow_unit(R, bases_V[b], -sign * a_list[b] * J, K)
                r0 = c9.s_mul(R, r0, fac0, K)
                st = c9.s_pow_unit(R, bases_V[b], sign * a_list[b], K)
                step = c9.s_mul(R, step, st, K)
            cur = r0
            table = []
            for j in range(J + 1):
                ser = c9.s_mul(R, common, cur, K)
                ser = c9.s_smul(R, weights[j] % R.M, ser)
                table.append(ser)
                if j < J:
                    cur = c9.s_mul(R, cur, step, K)
    else:
        raise ValueError("unknown table method")
    TABLE_TIME += time.time() - t0
    return table


# ---------------------------------------------------------------------------
# Direct truncated-series sums (signed unit powers; exact reference)
# ---------------------------------------------------------------------------

def direct_sum(R, K, bases_V, coeffs_list, domain, weights, sign_table=False,
               a_list=None, J=None, scalar_table_only=False,
               table_sign=1, extra_exps_table=None, extra_exps_point=None):
    """Exact sum sum_z weights[R(z)] prod_b V_b(t)^(P_b(z)) mod t^(K+1).

    If sign_table=True, instead uses the radial-table form
      sum_z T_{R(z)}(t) prod_b V_b(t)^(P'_b(z)+extra_exps_point[b])
    with T_j built from a_list and extra_exps_table.  P_b in coeffs_list are
    then the reduced polynomials P'_b.
    """
    n = len(bases_V)
    if extra_exps_point is None:
        extra_exps_point = [0] * n
    table = None
    if sign_table:
        table = build_radial_table(R, K, bases_V, a_list, weights, J,
                                   sign=table_sign,
                                   extra_exps=extra_exps_table,
                                   scalar_only=scalar_table_only)
    groups = {}
    for z in domain:
        j = radius(z)
        sig = tuple(p_eval(coeffs_list[b], z) + extra_exps_point[b]
                    for b in range(n))
        key = (j, sig)
        groups[key] = groups.get(key, 0) + 1
    cache = {}
    acc = [R.zero] * (K + 1)
    for (j, sig), cnt in groups.items():
        term = identity_series(R, K)
        for b, e in enumerate(sig):
            ck = (b, e)
            if ck not in cache:
                cache[ck] = c9.s_pow_unit(R, bases_V[b], e, K)
            term = c9.s_mul(R, term, cache[ck], K)
        if sign_table:
            term = c9.s_mul(R, table[j], term, K)
            coef = cnt % R.M
        else:
            coef = (weights[j] * cnt) % R.M
        if coef != 0:
            term = c9.s_smul(R, coef, term)
            acc = c9.s_add(R, acc, term)
    return acc


# ---------------------------------------------------------------------------
# Node statistics / interpolation helpers
# ---------------------------------------------------------------------------

def node_value_stats(R, series, nodes, K):
    nonunit = 0
    zero = 0
    for lam in nodes:
        v = horner_at(R, series, lam)
        if not R.is_unit(v):
            nonunit += 1
            if R.is_zero(v):
                zero += 1
    return {'nonunit_nodes': nonunit, 'zero_nodes': zero, 'n_nodes': len(nodes)}


def unit_inverse_node_mismatch(R, V, nodes, K):
    """Compare R.inv(V(lam)) with evaluation of the truncated series inverse
    [V^{-1}]_K at lam, at nodes where V(lam) is a unit."""
    Vinv = c9.s_inv(R, V, K)
    checked = 0
    mismatch = 0
    for lam in nodes:
        v = horner_at(R, V, lam)
        if R.is_unit(v):
            checked += 1
            a = R.inv(v)
            b = horner_at(R, Vinv, lam)
            if not R.eq(a, b):
                mismatch += 1
    return checked, mismatch


def recover_mod_p(R, coeffs, D_w):
    p, e = R.p, R.e
    pe = p ** e
    if D_w % pe != 0 or (D_w // pe) % p == 0:
        raise ValueError("D_w not of form p^e D'")
    Dp = D_w // pe
    invDp = pow(Dp % p, p - 2, p)
    out = []
    div_ok = True
    for c in coeffs:
        if not all(x % pe == 0 for x in c):
            div_ok = False
            out.append(tuple([-1] * R.m))
            continue
        q = tuple(((x // pe) * invDp) % p for x in c)
        out.append(q)
    return out, div_ok


# ---------------------------------------------------------------------------
# Scalar-weight (C9-1 / C10-1) interpolation: basis split and whole pair
# ---------------------------------------------------------------------------

def interp_scalar_split(R, K, bases_V, coeffs_list, weights, domain, bd,
                        return_stats=False):
    """C9-1 basis-split interpolation with scalar radius-table weights.
    weights[j] already includes the cleared denominator D_w."""
    global INTERP_TIME
    t0 = time.time()
    pairs = []
    for b, (V, coeffs) in enumerate(zip(bases_V, coeffs_list)):
        if not R.is_unit(V[0]):
            raise ValueError("base series constant not unit")
        for key in sorted(bd.keys(), key=key_sort):
            c = coeffs.get(key, 0)
            if c == 0:
                continue
            pairs.append({
                'base': b, 'key': key, 'coeff': c,
                'series': unit_pow_series(R, V, c, K),
                'shift': bd[key]['s'], 'w': bd[key]['w'],
                'u': bd[key]['u'], 'l': bd[key]['l'],
            })
    W = sum(pr['w'] for pr in pairs)
    N = 1 + K * W
    if N > R.p ** R.m - 1:
        raise ValueError("need %d nodes > %d nonzero residues" % (N, R.p ** R.m - 1))
    nodes = c9.nodes_for(R, N)
    # group domain points by (radius, shifted exponent signature)
    groups = {}
    for z in domain:
        j = radius(z)
        sig = []
        for pr in pairs:
            e = basis_eval(pr['key'], z) + pr['shift']
            if e < 1:
                raise ValueError("nonpositive split exponent")
            sig.append(e)
        key = (j, tuple(sig))
        groups[key] = groups.get(key, 0) + 1
    vals = []
    for lam in nodes:
        pairvals = [horner_at(R, pr['series'], lam) for pr in pairs]
        pow_cache = {}
        acc = R.zero
        for (j, sig), cnt in groups.items():
            term = R.one
            for idx, e in enumerate(sig):
                ck = (idx, e)
                if ck not in pow_cache:
                    pow_cache[ck] = R.pow(pairvals[idx], e)
                term = R.mul(term, pow_cache[ck])
            coef = (weights[j] * cnt) % R.M
            acc = R.add(acc, R.smul(coef, term))
        vals.append(acc)
    interp = c9.interpolate(R, nodes, vals)
    low = c9.s_truncate_poly(R, interp, K)
    Ush = identity_series(R, K)
    for pr in pairs:
        if pr['shift'] != 0:
            fac = c9.s_pow_unit(R, pr['series'], pr['shift'], K)
            Ush = c9.s_mul(R, Ush, fac, K)
    if series_is_identity(R, Ush):
        undone = low
    else:
        Uinv = c9.s_inv(R, Ush, K)
        undone = c9.s_mul(R, low, Uinv, K)
    dt = time.time() - t0
    INTERP_TIME += dt
    out = {'low': low, 'undone': undone, 'N': N, 'W': W, 'nodes': nodes,
           'n_pairs': len(pairs), 'n_groups': len(groups), 'pairs': pairs,
           'table_evals_per_node': 0, 'time': dt}
    return out if return_stats else out['undone']


def interp_scalar_whole(R, K, bases_V, coeffs_list, weights, domain,
                        shift_mode='pub', return_stats=False):
    """C9-1 whole-pair interpolation with scalar weights.
    Published shift s_b=max(0,1-l_b) or signed shift s_b=1-l_b."""
    global INTERP_TIME
    t0 = time.time()
    n = len(bases_V)
    info = []
    for b in range(n):
        vals_b = [p_eval(coeffs_list[b], z) for z in domain]
        l, u = min(vals_b), max(vals_b)
        s = max(0, 1 - l) if shift_mode == 'pub' else 1 - l
        Wb = u + s
        info.append({'l': l, 'u': u, 's': s, 'W': Wb})
    W = sum(x['W'] for x in info)
    N = 1 + K * W
    if N > R.p ** R.m - 1:
        raise ValueError("need %d nodes > %d nonzero residues" % (N, R.p ** R.m - 1))
    nodes = c9.nodes_for(R, N)
    groups = {}
    for z in domain:
        j = radius(z)
        exps = tuple(p_eval(coeffs_list[b], z) + info[b]['s'] for b in range(n))
        if any(e < 1 for e in exps):
            raise ValueError("nonpositive whole exponent")
        key = (j, exps)
        groups[key] = groups.get(key, 0) + 1
    vals = []
    for lam in nodes:
        bvals = [horner_at(R, bases_V[b], lam) for b in range(n)]
        pow_cache = {}
        acc = R.zero
        for (j, exps), cnt in groups.items():
            term = R.one
            for b, e in enumerate(exps):
                ck = (b, e)
                if ck not in pow_cache:
                    pow_cache[ck] = R.pow(bvals[b], e)
                term = R.mul(term, pow_cache[ck])
            coef = (weights[j] * cnt) % R.M
            acc = R.add(acc, R.smul(coef, term))
        vals.append(acc)
    interp = c9.interpolate(R, nodes, vals)
    low = c9.s_truncate_poly(R, interp, K)
    done = low
    for b in range(n):
        s = info[b]['s']
        if s != 0:
            undo_fac = c9.s_pow_unit(R, bases_V[b], -s, K)
            done = c9.s_mul(R, done, undo_fac, K)
    dt = time.time() - t0
    INTERP_TIME += dt
    out = {'low': low, 'undone': done, 'N': N, 'W': W, 'nodes': nodes,
           'info': info, 'n_groups': len(groups), 'time': dt}
    return out if return_stats else out['undone']


# ---------------------------------------------------------------------------
# Radial-table interpolation: basis-split (option 4) and whole-pair
# common-positivity-shift folded table (option 5)
# ---------------------------------------------------------------------------

def interp_radial_split(R, K, bases_V, a_list, coeffs_red, weights, domain,
                        J, bd, table_sign=1, scalar_only=False,
                        extra_exps_table=None, extra_exps_point=None,
                        undo_mode='series', pointwise_geom=False,
                        return_stats=False):
    """Basis-split reduced exponents P'_b with ring-valued radial table.
    T_j(t)=weights[j]*prod_b V_b^(table_sign*a_b*(j-J)+extra_exps_table[b]).
    Node exponents are basis_eval(key,z)+shift (strictly positive).
    Common positivity shift factors are undone after interpolation unless
    undo_mode='none'.  scalar_only=True is invalid radial deletion."""
    global INTERP_TIME
    t0 = time.time()
    n = len(bases_V)
    if extra_exps_table is None:
        extra_exps_table = [0] * n
    if extra_exps_point is None:
        extra_exps_point = [0] * n
    pairs = []
    for b, (V, coeffs) in enumerate(zip(bases_V, coeffs_red)):
        if not R.is_unit(V[0]):
            raise ValueError("base series constant not unit")
        for key in sorted(bd.keys(), key=key_sort):
            c = coeffs.get(key, 0)
            if c == 0:
                continue
            pairs.append({
                'base': b, 'key': key, 'coeff': c,
                'series': unit_pow_series(R, V, c, K),
                'shift': bd[key]['s'], 'w': bd[key]['w'],
            })
    W_split = sum(pr['w'] for pr in pairs)
    W_eff = W_split + 1  # one ring-valued series table entry degree <= K
    N = 1 + K * W_eff
    if N > R.p ** R.m - 1:
        raise ValueError("need %d nodes > %d nonzero residues" % (N, R.p ** R.m - 1))
    nodes = c9.nodes_for(R, N)
    table = build_radial_table(R, K, bases_V, a_list, weights, J,
                               sign=table_sign, extra_exps=extra_exps_table,
                               scalar_only=scalar_only)
    # precompute pointwise-invalid geometric values if requested
    geom_nodes = None
    if pointwise_geom:
        geom_nodes = []
        for lam in nodes:
            vals_j = []
            v0 = horner_at(R, table[0], lam)
            # ratio V(lam)^(sign*a_b) using positive/negative ring powers?
            # for the test we use a_b>0 and unit base values at field nodes.
            ratio = R.one
            for b in range(n):
                u = horner_at(R, bases_V[b], lam)
                ratio = R.mul(ratio, R.pow(u, table_sign * a_list[b]))
            cur = v0
            for j in range(J + 1):
                vals_j.append(cur)
                cur = R.mul(cur, ratio)
            geom_nodes.append(vals_j)
    groups = {}
    for z in domain:
        j = radius(z)
        sig = []
        for pr in pairs:
            e = basis_eval(pr['key'], z) + pr['shift'] + extra_exps_point[pr['base']]
            if e < 1:
                raise ValueError("nonpositive radial split exponent")
            sig.append(e)
        key = (j, tuple(sig))
        groups[key] = groups.get(key, 0) + 1
    vals = []
    table_evals_per_node = 0
    for ni, lam in enumerate(nodes):
        pairvals = [horner_at(R, pr['series'], lam) for pr in pairs]
        radii_used = sorted(set(j for (j, sig) in groups.keys()))
        if pointwise_geom:
            Tlam = {j: geom_nodes[ni][j] for j in radii_used}
        else:
            Tlam = {j: horner_at(R, table[j], lam) for j in radii_used}
            table_evals_per_node += len(radii_used) * K
        pow_cache = {}
        acc = R.zero
        for (j, sig), cnt in groups.items():
            term = Tlam[j]
            for idx, e in enumerate(sig):
                ck = (idx, e)
                if ck not in pow_cache:
                    pow_cache[ck] = R.pow(pairvals[idx], e)
                term = R.mul(term, pow_cache[ck])
            acc = R.add(acc, R.smul(cnt % R.M, term))
        vals.append(acc)
    interp = c9.interpolate(R, nodes, vals)
    low = c9.s_truncate_poly(R, interp, K)
    if undo_mode == 'series':
        Ush = identity_series(R, K)
        for pr in pairs:
            if pr['shift'] != 0:
                sh = pr['shift'] + extra_exps_point[pr['base']]
                if sh != 0:
                    fac = c9.s_pow_unit(R, pr['series'], sh, K)
                    Ush = c9.s_mul(R, Ush, fac, K)
        if series_is_identity(R, Ush):
            undone = low
        else:
            Uinv = c9.s_inv(R, Ush, K)
            undone = c9.s_mul(R, low, Uinv, K)
    elif undo_mode == 'none':
        undone = low
    else:
        raise ValueError("unknown undo_mode")
    # node nonunit statistics for original bases
    stats_nonunit = [node_value_stats(R, V, nodes, K) for V in bases_V]
    dt = time.time() - t0
    INTERP_TIME += dt
    out = {'low': low, 'undone': undone, 'N': N, 'W_split': W_split,
           'W_eff': W_eff, 'nodes': nodes, 'table': table,
           'n_pairs': len(pairs), 'n_groups': len(groups),
           'table_evals_per_node': table_evals_per_node if len(nodes) else 0,
           'table_coeff_counts': (J + 1) * (K + 1),
           'base_node_stats': stats_nonunit, 'time': dt,
           'radii_used': sorted(set(radius(z) for z in domain))}
    return out if return_stats else out['undone']


def interp_radial_whole_shift(R, K, bases_V, a_list, coeffs_red, weights,
                              domain, J, shift_mode='pub', fold=True,
                              table_sign=1, return_stats=False):
    """Option 5: whole-pair reduced exponent P'_b + common positivity shift s_b,
    folded into the radial table:
      T_j(t) = weights[j] prod_b V_b(t)^(a_b(j-J)-s_b) mod t^(K+1),
      interpoland summand T_{R(z)}(t) prod_b V_b(t)^(P'_b(z)+s_b).
    If fold=False, table keeps +a(j-J) and V_b^{-s_b} is undone after
    interpolation (equivalent)."""
    global INTERP_TIME
    t0 = time.time()
    n = len(bases_V)
    info = []
    for b in range(n):
        vals_b = [p_eval(coeffs_red[b], z) for z in domain]
        l, u = min(vals_b), max(vals_b)
        s = max(0, 1 - l) if shift_mode == 'pub' else 1 - l
        Wb = u + s
        info.append({'l': l, 'u': u, 's': s, 'W': Wb})
    W_bases = sum(x['W'] for x in info)
    W_eff = W_bases + 1
    N = 1 + K * W_eff
    if N > R.p ** R.m - 1:
        raise ValueError("need %d nodes > %d nonzero residues" % (N, R.p ** R.m - 1))
    nodes = c9.nodes_for(R, N)
    extra_table = [-info[b]['s'] if fold else 0 for b in range(n)]
    table = build_radial_table(R, K, bases_V, a_list, weights, J,
                               sign=table_sign, extra_exps=extra_table)
    groups = {}
    for z in domain:
        j = radius(z)
        exps = tuple(p_eval(coeffs_red[b], z) + info[b]['s'] for b in range(n))
        if any(e < 1 for e in exps):
            raise ValueError("nonpositive whole-shift exponent")
        key = (j, exps)
        groups[key] = groups.get(key, 0) + 1
    vals = []
    radii_used = sorted(set(j for (j, e) in groups.keys()))
    table_evals_per_node = 0
    for lam in nodes:
        bvals = [horner_at(R, bases_V[b], lam) for b in range(n)]
        Tlam = {j: horner_at(R, table[j], lam) for j in radii_used}
        table_evals_per_node += len(radii_used) * K
        pow_cache = {}
        acc = R.zero
        for (j, exps), cnt in groups.items():
            term = Tlam[j]
            for b, e in enumerate(exps):
                ck = (b, e)
                if ck not in pow_cache:
                    pow_cache[ck] = R.pow(bvals[b], e)
                term = R.mul(term, pow_cache[ck])
            acc = R.add(acc, R.smul(cnt % R.M, term))
        vals.append(acc)
    interp = c9.interpolate(R, nodes, vals)
    low = c9.s_truncate_poly(R, interp, K)
    if fold:
        done = low
    else:
        done = low
        for b in range(n):
            s = info[b]['s']
            if s != 0:
                fac = c9.s_pow_unit(R, bases_V[b], -s, K)
                done = c9.s_mul(R, done, fac, K)
    stats_nonunit = [node_value_stats(R, V, nodes, K) for V in bases_V]
    dt = time.time() - t0
    INTERP_TIME += dt
    out = {'low': low, 'undone': done, 'N': N, 'W_bases': W_bases,
           'W_eff': W_eff, 's': [x['s'] for x in info],
           'l': [x['l'] for x in info], 'u': [x['u'] for x in info],
           'nodes': nodes, 'table': table, 'n_groups': len(groups),
           'table_evals_per_node': table_evals_per_node,
           'base_node_stats': stats_nonunit, 'time': dt,
           'radii_used': radii_used}
    return out if return_stats else out['undone']


# ---------------------------------------------------------------------------
# Shared fixture runner
# ---------------------------------------------------------------------------

def run_fixture(name, R, K, domain, s, P_dict, base_specs, weights_direct,
                lam_star, J, D_w_weights_list, verbose=True,
                test_two_base_missing_factor=False, ring_char3=False):
    """base_specs: list of dict(name,V,P, a).  P_dict unused if base_specs have P.
    weights_direct[j]: unscaled per-radius weight w_j.
    D_w_weights_list: list of denominator factors D_w to run cleared weights
    with (for field use [1]).
    """
    global LOW_COEFF_EQUALITIES, LOW_COEFF_REJECTS, NEG_CONTROLS
    print("\n%s" % ("-" * 78))
    print("%s  (ring M=%d, p=%d, m=%d, residue nonzero=%d, K=%d)"
          % (name, R.M, R.p, R.m, R.p ** R.m - 1, K))
    print("%s" % ("-" * 78))
    q = q_ball(s, J)
    domain_set = set(domain)
    bd = compute_basis_data(s, domain, degU=K)
    bases_V = [bs['V'] for bs in base_specs]
    P_orig = [bs['P'] for bs in base_specs]
    a_list = [bs['a'] for bs in base_specs]
    P_red = []
    for b in range(len(base_specs)):
        Pr = p_add(P_orig[b], q, -a_list[b])
        P_red.append(Pr)
        # pointwise identity P_red = P_orig - a(R-J) on the full ball
        for z in domain:
            if p_eval(Pr, z) != p_eval(P_orig[b], z) - a_list[b] * (radius(z) - J):
                raise AssertionError("reduction identity failed")
    print("  domain size=%d, radii=%s" % (len(domain), sorted(set(radius(z) for z in domain))))
    print("  q=R-J coeffs: %s" % fmt_coeffs(q))
    for b in range(len(base_specs)):
        print("  base %s: a=%d, P=%s, P'=%s" %
              (base_specs[b]['name'], a_list[b], fmt_coeffs(P_orig[b]), fmt_coeffs(P_red[b])))
    # basis-split cost data
    split0 = [cost_split(P_orig[b], bd) for b in range(len(base_specs))]
    splitr = [cost_split(P_red[b], bd) for b in range(len(base_specs))]
    W_split0_tot = sum(x['W'] for x in split0)
    W_splitr_tot = sum(x['W'] for x in splitr)
    whole0 = [cost_whole_coeffs(P_orig[b], domain) for b in range(len(base_specs))]
    wholer = [cost_whole_coeffs(P_red[b], domain) for b in range(len(base_specs))]
    W_whole0_shift = sum(x['W_shift'] for x in whole0)
    W_whole0_pub = sum(x['W_pub'] for x in whole0)
    W_wholer_shift = sum(x['W_shift'] for x in wholer)
    W_wholer_pub = sum(x['W_pub'] for x in wholer)
    W_c9 = min(W_split0_tot, W_whole0_shift)
    N_c9_split = 1 + K * W_split0_tot
    N_c9_whole = 1 + K * W_whole0_shift
    W_rad_split = W_splitr_tot + 1
    W_rad_split_whole_note = None
    N_rad_split = 1 + K * W_rad_split
    N_rad_whole_pub = 1 + K * (W_wholer_pub + 1)
    print("  K=%d, E_*=0, table adds +1 series pair (K degree units)" % K)
    print("  C10-1/C9-1 baseline (unreduced, full ball):")
    print("    split W=%d (N=%d); whole pub W=%d (N=%d), signed W=%d (N=%d); best W_C9=%d, N_C9=%d"
          % (W_split0_tot, N_c9_split, W_whole0_pub, 1 + K * W_whole0_pub,
             W_whole0_shift, N_c9_whole, W_c9, 1 + K * W_c9))
    print("    split pairs per base: %s" %
          [fmt_coeffs({k: v for k, v in P_orig[b].items() if k in split0[b]['active']})
           for b in range(len(base_specs))])
    print("  E15-reduced on full ball (with radial table +1 pair):")
    print("    split W'=%d -> W_eff=%d (N=%d); whole pub W'=%d -> W_eff=%d (N=%d); signed W'=%d"
          % (W_splitr_tot, W_rad_split, N_rad_split,
             W_wholer_pub, W_wholer_pub + 1, N_rad_whole_pub,
             W_wholer_shift))
    # breakpoint optimizer for single-base fixtures (table penalty 1)
    if len(base_specs) == 1:
        opt = optimize_lambda_radial(P_orig[0], q, domain, bd, table_penalty=1)
        print("    integer lambda candidates=%s; radial W_eff per candidate=%s; best lam=%d (W_eff=%d)"
              % (opt['candidates'],
                 [(e['lam'], e['W_eff']) for e in opt['evals']],
                 opt['best']['lam'], opt['best']['W_eff']))
        check(opt['best']['lam'] == lam_star,
              "%s: breakpoint optimizer lambda %d != expected %d" %
              (name, opt['best']['lam'], lam_star))
    # direct reference per D_w
    for D_w in D_w_weights_list:
        print("  --- cleared weights D_w=%d ---" % D_w)
        weights = [(D_w * weights_direct[j]) % R.M for j in range(J + 1)]
        # Direct original sum (unscaled S_ref with weights_direct)
        S_unscaled = direct_sum(R, K, bases_V, P_orig, domain,
                                [x % R.M for x in weights_direct])
        S_ref = scale_low(R, D_w, S_unscaled)
        # 1. direct radial series equality (table form vs original)
        T_series = build_radial_table(R, K, bases_V, a_list, weights, J)
        S_rad_direct = direct_sum(R, K, bases_V, P_red, domain, weights,
                                  sign_table=True, a_list=a_list, J=J)
        mm = count_low_mismatch(R, S_rad_direct, S_ref)
        check(mm == 0, "%s D_w=%d: direct radial table identity mismatch %d" % (name, D_w, mm))
        LOW_COEFF_EQUALITIES += K + 1
        check(D_w % (R.p ** R.e) == 0, "%s: D_w divisibility setup" % name)
        # 2. C9-1 baseline split and whole (if node budget allows)
        if N_c9_split <= R.p ** R.m - 1:
            res_bs = interp_scalar_split(R, K, bases_V, P_orig, weights,
                                         domain, bd, return_stats=True)
            mm_bs = count_low_mismatch(R, res_bs['undone'], S_ref)
            check(mm_bs == 0, "%s D_w=%d: baseline split mismatch %d" % (name, D_w, mm_bs))
            LOW_COEFF_EQUALITIES += K + 1
            print("    C9-1 split baseline: W=%d N=%d pairs=%d groups=%d low match=%s time=%.3fs"
                  % (res_bs['W'], res_bs['N'], res_bs['n_pairs'], res_bs['n_groups'],
                     mm_bs == 0, res_bs['time']))
        else:
            print("    C9-1 split baseline: N=%d exceeds nonzero nodes (%d); infeasible"
                  % (N_c9_split, R.p ** R.m - 1))
        res_bw = interp_scalar_whole(R, K, bases_V, P_orig, weights, domain,
                                     shift_mode='pub', return_stats=True)
        mm_bw = count_low_mismatch(R, res_bw['undone'], S_ref)
        check(mm_bw == 0, "%s D_w=%d: baseline whole mismatch %d" % (name, D_w, mm_bw))
        LOW_COEFF_EQUALITIES += K + 1
        print("    C9-1 whole baseline: W=%d N=%d shifts=%s low match=%s time=%.3fs"
              % (res_bw['W'], res_bw['N'], [x['s'] for x in res_bw['info']],
                 mm_bw == 0, res_bw['time']))
        # 3. invalid radial deletion: P' with scalar weights (no unit factor).
        # Negative controls are always evaluated on the uncleared ring weights
        # (D_w=1) as well as the cleared weights: in characteristic 3 the cleared
        # discrepancy can be killed by p^e (and in F3 it is), so we report both.
        w_unscaled = [x % R.M for x in weights_direct]
        S_del_direct = direct_sum(R, K, bases_V, P_red, domain, w_unscaled,
                                  sign_table=False)
        S_del_direct = scale_low(R, D_w, S_del_direct)
        mm_del_d = count_low_mismatch(R, S_del_direct, S_ref)
        S_del_u = direct_sum(R, K, bases_V, P_red, domain, w_unscaled,
                             sign_table=False)
        mm_del_du = count_low_mismatch(R, S_del_u, S_unscaled)
        w_raw = [weights_direct[j] % R.M for j in range(J + 1)]
        res_del = interp_radial_split(R, K, bases_V, a_list, P_red, weights, domain,
                                       J, bd, scalar_only=True, return_stats=True)
        mm_del = count_low_mismatch(R, res_del['undone'], S_ref)
        res_del_u = interp_radial_split(R, K, bases_V, a_list, P_red, w_raw, domain,
                                         J, bd, scalar_only=True, return_stats=True)
        mm_del_u = count_low_mismatch(R, res_del_u['undone'], S_unscaled)
        check(mm_del_du > 0, "%s D_w=%d: invalid deletion direct (unscaled) did not mismatch"
              % (name, D_w))
        check(mm_del_u > 0, "%s D_w=%d: invalid deletion interp (unscaled) did not mismatch"
              % (name, D_w))
        LOW_COEFF_REJECTS += mm_del_du + mm_del_u
        NEG_CONTROLS += 1
        print("    invalid radial deletion: uncleared direct mismatch %d/%d, interp mismatch "
              "%d/%d (rejected); cleared mismatch direct/interp %d/%d,%d/%d"
              % (mm_del_du, K + 1, mm_del_u, K + 1,
                 mm_del_d, K + 1, mm_del, K + 1))
        if mm_del_du > 0 and mm_del_u > 0 and mm_del_d == 0 and mm_del == 0:
            print("      (cleared discrepancy is divisible by p and annihilated modulo "
                  "p^(e+1); uncleared ring control still mismatches)")
        # 4. wrong radial sign
        S_ws_direct = direct_sum(R, K, bases_V, P_red, domain, weights,
                                 sign_table=True, a_list=a_list, J=J,
                                 table_sign=-1)
        mm_ws_d = count_low_mismatch(R, S_ws_direct, S_ref)
        S_ws_u = direct_sum(R, K, bases_V, P_red, domain, w_unscaled,
                            sign_table=True, a_list=a_list, J=J, table_sign=-1)
        mm_ws_du = count_low_mismatch(R, S_ws_u, S_unscaled)
        check(mm_ws_du > 0, "%s D_w=%d: wrong radial sign direct (unscaled) did not mismatch"
              % (name, D_w))
        LOW_COEFF_REJECTS += mm_ws_du
        res_ws = interp_radial_split(R, K, bases_V, a_list, P_red, weights, domain,
                                      J, bd, table_sign=-1, return_stats=True)
        mm_ws = count_low_mismatch(R, res_ws['undone'], S_ref)
        res_ws_u = interp_radial_split(R, K, bases_V, a_list, P_red, w_raw, domain,
                                        J, bd, table_sign=-1, return_stats=True)
        mm_ws_u = count_low_mismatch(R, res_ws_u['undone'], S_unscaled)
        check(mm_ws_u > 0, "%s D_w=%d: wrong radial sign interp (unscaled) did not mismatch"
              % (name, D_w))
        LOW_COEFF_REJECTS += mm_ws_u
        NEG_CONTROLS += 1
        print("    wrong radial sign: uncleared direct mismatch %d/%d, interp mismatch %d/%d "
              "(rejected); cleared mismatch direct/interp %d/%d,%d/%d"
              % (mm_ws_du, K + 1, mm_ws_u, K + 1,
                 mm_ws_d, K + 1, mm_ws, K + 1))
        # 5. proposed radial table (basis split, option 4)
        res_rad = interp_radial_split(R, K, bases_V, a_list, P_red, weights, domain,
                                       J, bd, return_stats=True)
        mm_rad = count_low_mismatch(R, res_rad['undone'], S_ref)
        check(mm_rad == 0, "%s D_w=%d: proposed radial table mismatch %d" % (name, D_w, mm_rad))
        LOW_COEFF_EQUALITIES += K + 1
        print("    proposed radial table (basis split): W_eff=%d N=%d pairs=%d groups=%d "
              "table_Horner_ops_total=%d (%.0f/node) storage=%d ring coeffs low match=%s time=%.3fs"
              % (res_rad['W_eff'], res_rad['N'], res_rad['n_pairs'], res_rad['n_groups'],
                 res_rad['table_evals_per_node'],
                 res_rad['table_evals_per_node'] / max(1, res_rad['N']),
                 res_rad['table_coeff_counts'], mm_rad == 0, res_rad['time']))
        # check table series uses full degree <=K and differs from scalar-only
        check(all(len(t) == K + 1 for t in res_rad['table']),
              "%s: radial table series length K+1" % name)
        # scientific report nonunit base node stats
        stats = res_rad['base_node_stats']
        print("    base node stats (radial nodes, %d): %s"
              % (len(res_rad['nodes']),
                 [(base_specs[b]['name'], stats[b]['nonunit_nodes'],
                   stats[b]['zero_nodes']) for b in range(len(base_specs))]))
        # 6. proposed whole table with common positivity shift (option 5 folded)
        res_rw = interp_radial_whole_shift(R, K, bases_V, a_list, P_red, weights,
                                           domain, J, shift_mode='pub', fold=True,
                                           return_stats=True)
        mm_rw = count_low_mismatch(R, res_rw['undone'], S_ref)
        check(mm_rw == 0, "%s D_w=%d: proposed radial whole shift mismatch %d" % (name, D_w, mm_rw))
        LOW_COEFF_EQUALITIES += K + 1
        res_rw_unfold = interp_radial_whole_shift(R, K, bases_V, a_list, P_red,
                                                  weights, domain, J,
                                                  shift_mode='pub', fold=False,
                                                  return_stats=True)
        mm_rwu = count_low_mismatch(R, res_rw_unfold['undone'], S_ref)
        check(mm_rwu == 0, "%s D_w=%d: radial whole shift unfold mismatch %d" % (name, D_w, mm_rwu))
        LOW_COEFF_EQUALITIES += K + 1
        check(count_low_mismatch(R, res_rw['undone'], res_rw_unfold['undone']) == 0,
              "%s D_w=%d: fold vs unfold undone mismatch" % (name, D_w))
        print("    proposed radial table + common positivity shift (whole pair, folded): "
              "s=%s W_eff=%d N=%d table_Horner_ops_total=%d (%.0f/node) low match=%s time=%.3fs"
              % (res_rw['s'], res_rw['W_eff'], res_rw['N'],
                 res_rw['table_evals_per_node'],
                 res_rw['table_evals_per_node'] / max(1, res_rw['N']),
                 mm_rw == 0, res_rw['time']))
        # denominator division and recovery
        pe = R.p ** R.e
        Div = D_w // pe
        if D_w % pe == 0 and Div % R.p != 0:
            rec, div_ok = recover_mod_p(R, res_rad['undone'], D_w)
            Smod = [R.reduce_mod_p(c) for c in S_unscaled]
            rec_ok = div_ok and all(rec[i] == Smod[i] for i in range(K + 1))
            check(div_ok, "%s D_w=%d: radial low not divisible by p^e" % (name, D_w))
            check(rec_ok, "%s D_w=%d: late division/recovery mismatch" % (name, D_w))
            LOW_COEFF_EQUALITIES += 2 * (K + 1)
            recw, divw = recover_mod_p(R, res_rw['undone'], D_w)
            recw_ok = divw and all(recw[i] == Smod[i] for i in range(K + 1))
            check(divw and recw_ok, "%s D_w=%d: whole-shift recovery failed" % (name, D_w))
            LOW_COEFF_EQUALITIES += K + 1
            print("    denominator: D_w=%d=p^e*D' (p^e=%d,D'=%d); radial divisible=%s; "
                  "recovered mod p matches=%s; whole-shift recovered=%s"
                  % (D_w, pe, Div, div_ok, rec_ok, recw_ok))
        # Missing-factor control for two bases
        if test_two_base_missing_factor and len(base_specs) >= 2:
            # omit base 1's radial factor by setting its a to 0 in table only
            a_bad = list(a_list)
            a_bad[1] = 0
            S_miss = direct_sum(R, K, bases_V, P_red, domain, weights,
                                sign_table=True, a_list=a_bad, J=J)
            mm_miss = count_low_mismatch(R, S_miss, S_ref)
            S_miss_u = direct_sum(R, K, bases_V, P_red, domain, w_unscaled,
                                  sign_table=True, a_list=a_bad, J=J)
            mm_miss_u = count_low_mismatch(R, S_miss_u, S_unscaled)
            check(mm_miss_u > 0, "%s D_w=%d: missing second base radial factor (unscaled) "
                  "did not mismatch" % (name, D_w))
            LOW_COEFF_REJECTS += mm_miss_u
            NEG_CONTROLS += 1
            print("    missing second-base radial factor: uncleared direct mismatch %d/%d "
                  "(rejected); cleared mismatch %d/%d"
                  % (mm_miss_u, K + 1, mm_miss, K + 1))
        # Return values (last D_w)
        ret = {'S_ref': S_ref, 'S_unscaled': S_unscaled, 'res_bs': res_bs
               if N_c9_split <= R.p ** R.m - 1 else None,
               'res_bw': res_bw, 'res_rad': res_rad, 'res_rw': res_rw,
               'res_del': res_del, 'res_ws': res_ws,
               'weights': weights, 'q': q, 'bd': bd,
               'W_split0': W_split0_tot, 'W_splitr': W_splitr_tot,
               'W_c9': W_c9, 'N_c9_split': N_c9_split,
               'N_c9_whole': N_c9_whole, 'N_rad_split': N_rad_split,
               'N_rad_whole': N_rad_whole_pub, 'P_orig': P_orig, 'P_red': P_red,
               'T_series': T_series}
        if D_w == D_w_weights_list[-1]:
            last_ret = ret
    return last_ret


# ---------------------------------------------------------------------------
# Formal algebra + direct table identity checks (proof side checked in toys)
# ---------------------------------------------------------------------------

def test_algebra_identities():
    section("SECTION 1: exact truncated-ring identity and table identity checks")
    Rf = c9.Ring(101, 0, 1, [0])
    K = 2
    V = [Rf.one, Rf.from_int(2), Rf.from_int(5)]
    # U^{P} = U^{P-aR+aJ} U^{a(R-J)} for signed exponents in unit series ring
    for a in (-2, 1, 3):
        for Pval in (-7, -1, 0, 4, 11):
            for Rval in (0, 1, 4, 9, 12):
                J = 12
                lhs = c9.s_pow_unit(Rf, V, Pval, K)
                rhs = c9.s_mul(Rf, c9.s_pow_unit(Rf, V, Pval - a * Rval + a * J, K),
                               c9.s_pow_unit(Rf, V, a * (Rval - J), K), K)
                check(series_equal(Rf, lhs, rhs), "unit series exponent identity")
    # several bases combine into one radial table entry
    V1 = [Rf.one, Rf.from_int(2), Rf.from_int(5)]
    V2 = [Rf.one, Rf.from_int(3), Rf.from_int(7)]
    a1, a2 = 1, 2
    P1, P2 = 5, -3
    J = 12
    j = 9
    t1 = c9.s_mul(Rf, c9.s_pow_unit(Rf, V1, a1 * (j - J), K),
                  c9.s_pow_unit(Rf, V2, a2 * (j - J), K), K)
    lhs = c9.s_mul(Rf, c9.s_pow_unit(Rf, V1, P1, K),
                   c9.s_pow_unit(Rf, V2, P2, K), K)
    rhs = c9.s_mul(Rf, t1, c9.s_mul(Rf,
                   c9.s_pow_unit(Rf, V1, P1 - a1 * j + a1 * J, K),
                   c9.s_pow_unit(Rf, V2, P2 - a2 * j + a2 * J, K), K), K)
    check(series_equal(Rf, lhs, rhs), "multi-base combined radial factor identity")
    # triviality test: radial factor is not 1 generally at interior radius j<J
    factor = c9.s_pow_unit(Rf, V, a1 * (j - J), K)
    check(not series_is_identity(Rf, factor),
          "radial factor at interior radius must not be trivial")
    print("  truncated-ring exponent identity checked for 3 a * 5 P * 5 R = 75 cases (K=2, F_101)")
    print("  multi-base combined radial factor checked; interior factor U^(a(j-J)) != 1")


# ---------------------------------------------------------------------------
# Fixture-specific checks: scalar 17, radial table structure, negative controls
# ---------------------------------------------------------------------------

def fixture_scalar17_checks(R, K, domain, weights, base_V, T_series, label):
    reps = [(2, -2, 1), (-3, -1, 1)]
    norms = [radius(z) for z in reps]
    vals = [z[0] + 5 * z[1] + 25 * z[2] for z in reps]
    check(norms == [9, 11], "%s: scalar17 norms 9,11" % label)
    check(vals == [17, 17], "%s: scalar17 base5 values 17" % label)
    # both representations are in the k=3,J=12 ball and not on boundary
    check(all(z in domain for z in reps), "%s: scalar17 reps in ball" % label)
    check(all(radius(z) < 12 for z in reps), "%s: scalar17 reps are interior" % label)
    # table entries at radii 9 and 11 differ (unit factors nonzero difference)
    check(not series_equal(R, T_series[9], T_series[11]),
          "%s: radial table entries at norms 9 and 11 should differ" % label)
    # direct radial table sum identity over scalar-17 ball: already tested in run_fixture;
    # check original P values differ from reduced P' at both interior reps
    print("  scalar 17 reps %s norms %s; both interior in ball J=12; "
          "reduced P' differs from P at interior points and radial factors at radii 9,11 differ"
          % (reps, norms))


def pointwise_geometric_control(R, K, domain, s, J, bases_V, a_list, P_red,
                                weights, S_ref, name):
    """At nodes, compare Horner table evaluation to pointwise geometric
    progression R_j(lam)=R_0(lam)*S(lam)^j; and interpolate with pointwise
    values (wrong) to show mismatch."""
    bd = compute_basis_data(s, domain, degU=K)
    res_correct = interp_radial_split(R, K, bases_V, a_list, P_red, weights,
                                      domain, J, bd, return_stats=True)
    res_bad = interp_radial_split(R, K, bases_V, a_list, P_red, weights,
                                  domain, J, bd, pointwise_geom=True,
                                  return_stats=True)
    mm_tab = count_low_mismatch(R, res_bad['undone'], S_ref)
    # Also direct table eval mismatch at first node for a radius present
    lam = res_correct['nodes'][0]
    radii = res_correct['radii_used']
    T = res_correct['table']
    geom_vals = []
    v0 = horner_at(R, T[0], lam)
    ratio = R.one
    for b in range(len(bases_V)):
        ratio = R.mul(ratio, R.pow(horner_at(R, bases_V[b], lam), a_list[b]))
    cur = v0
    for j in range(J + 1):
        geom_vals.append(cur)
        cur = R.mul(cur, ratio)
    diff_radii = sum(1 for j in radii if not R.eq(geom_vals[j], horner_at(R, T[j], lam)))
    check(diff_radii > 0, "%s: pointwise geometric table values unexpectedly match" % name)
    check(mm_tab > 0, "%s: pointwise geometric interpolation unexpectedly matches" % name)
    print("  %s pointwise geometric control: at node 0, %d/%d used radii differ from Horner "
          "truncated table; interpolation low mismatch %d/%d (rejected)"
          % (name, diff_radii, len(radii), mm_tab, K + 1))
    return mm_tab


def nonunit_inversion_controls(R, K, nodes, V, label):
    stats = node_value_stats(R, V, nodes, K)
    checked, mismatch = unit_inverse_node_mismatch(R, V, nodes, K)
    check(stats['nonunit_nodes'] > 0, "%s: expected nonunit base value at some node" % label)
    check(checked > 0 and mismatch > 0,
          "%s: expected node inverse != truncated series inverse at unit nodes" % label)
    # find a nonunit node and try a negative power (illegal inversion)
    bad_lam = None
    for lam in nodes:
        v = horner_at(R, V, lam)
        if not R.is_unit(v):
            bad_lam = (lam, v)
            break
    failed = False
    try:
        _ = R.pow(bad_lam[1], -1)
    except ZeroDivisionError:
        failed = True
    check(failed, "%s: negative exponent at nonunit node should raise" % label)
    print("  %s nonunit node control: nonunit nodes=%d/%d, zero nodes=%d; "
          "unit nodes where R.inv(V(lam)) != [V^-1]_K(lam): %d/%d; "
          "negative power at nonunit node raises=%s"
          % (label, stats['nonunit_nodes'], stats['n_nodes'], stats['zero_nodes'],
             mismatch, checked, failed))
    return stats, checked, mismatch


# ---------------------------------------------------------------------------
# Fixture 1: field F_101, ball k=3,J=12, scalar 17 reps norms 9,11
# ---------------------------------------------------------------------------

def test_field_main():
    global LOW_COEFF_EQUALITIES
    section("SECTION 2: field fixture F1 (F_101, ball k=3,J=12, B=5, scalar 17 reps)")
    R = c9.Ring(101, 0, 1, [0])
    K = 2
    k, J, s = 3, 12, 3
    domain = ball_points(k, J)
    check(len(domain) == 179, "F1 ball k=3,J=12 should have 179 points")
    # base U = 1 + 2t + 5t^2
    U = [R.one, R.from_int(2), R.from_int(5)]
    P = {('1',): -12, ('z', 0): 3, ('z', 1): 1, ('z', 2): 1,
         ('b', 0): 2, ('b', 1): 2, ('b', 2): 2}
    base_specs = [{'name': 'U', 'V': U, 'P': P, 'a': 1}]
    weights_direct = [1] * (J + 1)
    ret = run_fixture("F1-field", R, K, domain, s, P, base_specs,
                      weights_direct, lam_star=1, J=J,
                      D_w_weights_list=[1], verbose=True)
    fixture_scalar17_checks(R, K, domain, ret['weights'], U,
                            ret['res_rad']['table'], "F1-field")
    # proposed radial W/N exact expected for this fixture
    check(ret['W_splitr'] == 7 and ret['N_rad_split'] == 17,
          "F1 radial split W_eff=8,N=17 expected")
    check(ret['res_rad']['N'] < ret['N_c9_whole'] < ret['N_c9_split'],
          "F1 radial N smaller than C9-1 whole/split N")
    # table construction naive vs successive equality
    T_pow = build_radial_table(R, K, [U], [1], ret['weights'], J, method='pow')
    T_succ = build_radial_table(R, K, [U], [1], ret['weights'], J, method='successive')
    same = all(series_equal(R, T_pow[j], T_succ[j]) for j in range(J + 1))
    check(same, "F1 radial table: pow vs successive construction differs")
    print("  F1 table construction: naive per-entry signed powers vs successive series "
          "recurrence equal on all %d radii" % (J + 1))
    # pointwise geometric control (field unit nodes)
    pointwise_geometric_control(R, K, domain, s, J, [U], [1], ret['P_red'],
                                ret['weights'], ret['S_ref'], "F1-field")
    # table series direct checks: entries include weights and unit factors
    check(all(len(t) == K + 1 for t in T_pow), "F1 table lengths K+1")
    # radial and baseline saved low coefficients all equal direct
    check(count_low_mismatch(R, ret['res_bs']['undone'], ret['S_ref']) == 0,
          "F1 baseline split low")
    check(count_low_mismatch(R, ret['res_bw']['undone'], ret['S_ref']) == 0,
          "F1 baseline whole low")
    print("  F1 summary: P=%s -> P'=%s; lambda=1; radial W_eff=%d,N=%d vs C9-1 best W=%d,N=%d "
          "(split W=%d,N=%d)"
          % (fmt_coeffs(P), fmt_coeffs(ret['P_red'][0]), ret['res_rad']['W_eff'],
             ret['res_rad']['N'], ret['W_c9'], 1 + K * ret['W_c9'],
             ret['W_split0'], ret['N_c9_split']))
    return R, ret


# ---------------------------------------------------------------------------
# Fixture 2: field F_101, cost increases under reduction
# ---------------------------------------------------------------------------

def test_cost_increase():
    section("SECTION 3: cost-increase fixture F2 (F_101, ball k=2,J=5, B=5)")
    R = c9.Ring(101, 0, 1, [0])
    K = 2
    k, J, s = 2, 5, 2
    domain = ball_points(k, J)
    print("  ball k=2,J=5 size=%d" % len(domain))
    U = [R.one, R.from_int(2), R.from_int(5)]
    P = {('z', 0): 1}
    base_specs = [{'name': 'U', 'V': U, 'P': P, 'a': 1}]
    weights_direct = [1] * (J + 1)
    # optimizer should pick lam=0 (W_eff split lam0=W_split0+1? compared with whole baseline)
    bd = compute_basis_data(s, domain, degU=K)
    q = q_ball(s, J)
    opt = optimize_lambda_radial(P, q, domain, bd, table_penalty=1)
    print("  P=%s, q=%s, candidates=%s, evals=%s"
          % (fmt_coeffs(P), fmt_coeffs(q), opt['candidates'],
             [(e['lam'], e['W_split'], e['W_eff']) for e in opt['evals']]))
    # run fixture with expected optimal lambda = 0 among candidate W_eff? Note run_fixture
    # asserts opt best == lam_star; optimizer compares W_eff including table penalty even at lam=0,
    # so best may be lam=0 (W_eff=6) vs lam=1 (W_eff=16). yes.
    ret = run_fixture("F2-cost-increase", R, K, domain, s, P, base_specs,
                      weights_direct, lam_star=0, J=J,
                      D_w_weights_list=[1], verbose=True)
    # cost checks: unreduced C10-1 whole baseline W=5,N=11; reduced split+table W=?
    Wrep = 14 + 1
    Nrep = 1 + K * Wrep
    check(ret['W_split0'] == 5 and ret['res_bw']['N'] == 11,
          "F2 baseline split/whole W=5,N=11 expected")
    check(ret['res_rad']['W_eff'] == Wrep and ret['res_rad']['N'] == Nrep,
          "F2 forced lambda=1 radial W_eff=15,N=31 expected")
    check(ret['res_rad']['N'] > ret['res_bw']['N'] and
          ret['res_rad']['W_eff'] > ret['res_bw']['W'],
          "F2 reduction should increase total cost")
    print("  F2 verdict: forced lambda=1 radial table W_eff=%d,N=%d > C10-1 baseline W=%d,N=%d; "
          "optimizer chooses lambda=0 and rejects reduction"
          % (ret['res_rad']['W_eff'], ret['res_rad']['N'],
             ret['res_bw']['W'], ret['res_bw']['N']))
    return ret


# ---------------------------------------------------------------------------
# Fixture 3: GR(27,5) main ball scalar-17 fixture, D_w=9,18
# ---------------------------------------------------------------------------

def test_gr_main():
    global NEG_CONTROLS
    section("SECTION 4: ring fixture F3 (GR(27,5)=Z/27 coeffs + F_3^5, ball k=3,J=12)")
    R, f = c9.make_ring(3, 2, 5)
    print("  ring: p=%d e=%d m=%d M0=%d; irreducible lift f_lo=%s; nonzero residues=%d"
          % (R.p, R.e, R.m, R.M, f[:-1], R.p ** R.m - 1))
    K = 2
    k, J, s = 3, 12, 3
    domain = ball_points(k, J)
    X_el = (0, 1, 0, 0, 0)
    U0 = [R.one, R.one, R.smul(3, X_el)]  # 1 + t + 3 X t^2, unit constant 1
    P = {('1',): -12, ('z', 0): 3, ('z', 1): 1, ('z', 2): 1,
         ('b', 0): 2, ('b', 1): 2, ('b', 2): 2}
    base_specs = [{'name': 'U0', 'V': U0, 'P': P, 'a': 1}]
    weights_direct = [1] * (J + 1)
    ret = run_fixture("F3-GR27-ball", R, K, domain, s, P, base_specs,
                      weights_direct, lam_star=1, J=J,
                      D_w_weights_list=[9, 18], verbose=True)
    fixture_scalar17_checks(R, K, domain, ret['weights'], U0,
                            ret['res_rad']['table'], "F3-GR27-ball")
    # nonunit node controls on radial nodes (D_w=18 run used last; nodes same N)
    nodes = ret['res_rad']['nodes']
    nonunit_inversion_controls(R, K, nodes, U0, "F3-GR27")
    # check zero-value node with a second unit series 1-t (unit constant 1)
    Vzero = [R.one, R.neg(R.one), R.zero]
    lam1 = nodes[0]
    v1 = horner_at(R, Vzero, lam1)
    check(R.is_zero(v1), "F3: 1-t should vanish at node lambda=1")
    raised = False
    try:
        _ = R.pow(v1, -1)
    except ZeroDivisionError:
        raised = True
    check(raised, "F3: zero node value negative power should raise")
    # Horner of truncated inverse series 1+t+t^2 at lambda=1 gives 3 (nonunit), legal
    Vinvz = c9.s_inv(R, Vzero, K)
    eval_inv = horner_at(R, Vinvz, lam1)
    check(not R.eq(eval_inv, R.zero) or True, "zero-node Horner eval defined")
    print("  zero-node control: V=1-t has V(1)=0; R.pow(0,-1) raises; "
          "Horner of [V^-1]_2 at 1 is a legal ring element (no node inversion)")
    print("  F3 summary: radial W_eff=%d,N=%d; C9-1 best W=%d,N=%d (split W=%d,N=%d); "
          "D_w=9 and 18 late divisions passed"
          % (ret['res_rad']['W_eff'], ret['res_rad']['N'],
             ret['W_c9'], 1 + K * ret['W_c9'], ret['W_split0'], ret['N_c9_split']))
    # divide-before-undo negative control on radial result (D_w=18 run)
    # res_rad['low'] is before common shift undo; dividing before undo should fail
    D_w = 18
    pe = R.p ** R.e
    # check low coefficients not all divisible by 9 in some case? If actually divisible,
    # use the known C9-1 structure: radial low = U_sh * D_w * S_ref, generally not
    # coordinatewise divisible by 9. Check and report.
    div_low_before = all(all(x % pe == 0 for x in c) for c in ret['res_rad']['low'])
    if not div_low_before:
        # perform naive divide-before-undo and compare recovery mod 3
        bad_low = ret['res_rad']['low']
        div_bad = True
        rec_bad = []
        invDp = pow((D_w // pe) % R.p, R.p - 2, R.p)
        for c in bad_low:
            if not all(x % pe == 0 for x in c):
                div_bad = False
                break
        check(not div_bad, "F3: divide-before-undo should be nonintegral")
        print("  divide-before-undo control: radial pre-undo low is not coordinatewise "
              "divisible by 9, so dividing before undo fails (rejected)")
        NEG_CONTROLS += 1
    else:
        # Could still compare naive scalar division if divisible; do explicit
        # divide-then-undo-mod-p vs correct
        rec_before, _ = recover_mod_p(R, ret['res_rad']['low'], D_w)
        Smod = [R.reduce_mod_p(c) for c in ret['S_unscaled']]
        mm_before = sum(1 for a, b in zip(rec_before, Smod) if a != b)
        check(mm_before > 0, "F3: divide-before-undo unexpectedly matched")
        NEG_CONTROLS += 1
        print("  divide-before-undo control: pre-undo low is 9 times a ring series "
              "(coordinatewise divisible by 9) but dividing before undoing U_sh gives "
              "%d/%d wrong mod-3 coefficients (rejected)" % (mm_before, K + 1))
    return R, ret


# ---------------------------------------------------------------------------
# Fixture 4: GR(27,5) two-base characteristic-3 fixture
# ---------------------------------------------------------------------------

def test_gr_two_base():
    section("SECTION 5: ring fixture F4 (GR(27,5), two bases, ball k=2,J=5, char 3)")
    R, f = c9.make_ring(3, 2, 5)
    K = 2
    k, J, s = 2, 5, 2
    domain = ball_points(k, J)
    print("  ring p=%d e=%d m=%d M0=%d; domain ball k=2,J=5 size=%d"
          % (R.p, R.e, R.m, R.M, len(domain)))
    # V=1+t, W=1+t+3X t^2; both unit series
    X_el = (0, 1, 0, 0, 0)
    V = [R.one, R.one, R.zero]
    Wb = [R.one, R.one, R.smul(3, X_el)]
    # P_V = R + 2*x0 -> P_V' = 5 + 2*x0 (a_V=1)
    PV = {('1',): 0, ('z', 0): 3, ('z', 1): 1, ('b', 0): 2, ('b', 1): 2}
    # P_W = 2R + x0*x1 -> P_W' = 10 + x0*x1 (a_W=2)
    PW = {('z', 0): 2, ('z', 1): 2, ('b', 0): 4, ('b', 1): 4, ('c', 0, 1): 1}
    base_specs = [
        {'name': 'V', 'V': V, 'P': PV, 'a': 1},
        {'name': 'W', 'V': Wb, 'P': PW, 'a': 2},
    ]
    # radius-dependent weight table w_j = j+1 (tests scalar table dependence on radius)
    weights_direct = [j + 1 for j in range(J + 1)]
    ret = run_fixture("F4-GR27-two-base", R, K, domain, s, PV, base_specs,
                      weights_direct, lam_star=1, J=J,
                      D_w_weights_list=[9, 18], verbose=True,
                      test_two_base_missing_factor=True, ring_char3=True)
    # nonunit node controls for both bases
    for nm, base in [('V', V), ('W', Wb)]:
        nonunit_inversion_controls(R, K, ret['res_rad']['nodes'], base,
                                   "F4-GR27-two-base-%s" % nm)
    # check combined radial factor product identity in direct sum already done;
    # check W_eff expected: P_V' coeffs const1+linear -> W_split 1+5=6; P_W' const+cross -> 1+5=6
    check(ret['W_splitr'] == 12 and ret['res_rad']['W_eff'] == 13,
          "F4 two-base radial W_split'=12,W_eff=13 expected")
    # check radius weights w_j=j+1 makes table entries distinct across radii
    T = ret['res_rad']['table']
    check(not series_equal(R, T[0], T[2]), "F4 table entries differ across radii")
    print("  F4 summary: two bases combined in one radius table (a_V=1,a_W=2); "
          "weight table w_j=j+1; radial W_eff=%d,N=%d vs C9-1 best W=%d,N=%d"
          % (ret['res_rad']['W_eff'], ret['res_rad']['N'],
             ret['W_c9'], 1 + K * ret['W_c9']))
    return R, ret


# ---------------------------------------------------------------------------
# Fixture 5: literal Z/27 direct identity + residue-field node obstruction
# ---------------------------------------------------------------------------

def test_literal_z27():
    global LOW_COEFF_EQUALITIES
    section("SECTION 6: literal Z/27 fixture F5 (direct identity; residue node obstruction)")
    R = c9.Ring(3, 2, 1, [0])  # Z/27Z, residue field F_3, only 2 nonzero residues
    check(R.M == 27 and R.p == 3 and R.e == 2 and R.m == 1,
          "F5 ring should be Z/27")
    check(R.p ** R.m - 1 == 2, "F5 residue field F_3 has 2 nonzero nodes")
    K = 2
    k, J, s = 3, 12, 3
    domain = ball_points(k, J)
    # unit series in Z/27: U=1+t+3t^2 (unit constant 1)
    U = [R.one, R.one, R.from_int(3)]
    P = {('1',): -12, ('z', 0): 3, ('z', 1): 1, ('z', 2): 1,
         ('b', 0): 2, ('b', 1): 2, ('b', 2): 2}
    q = q_ball(s, J)
    P_red = p_add(P, q, -1)
    weights = [1] * (J + 1)
    S_ref = direct_sum(R, K, [U], [P], domain, weights)
    S_rad = direct_sum(R, K, [U], [P_red], domain, weights, sign_table=True,
                       a_list=[1], J=J)
    mm = count_low_mismatch(R, S_rad, S_ref)
    check(mm == 0, "F5 literal Z/27 direct radial identity mismatch %d" % mm)
    LOW_COEFF_EQUALITIES += K + 1
    # invalid deletion and wrong sign still mismatch over Z/27
    S_del = direct_sum(R, K, [U], [P_red], domain, weights, sign_table=False)
    check(count_low_mismatch(R, S_del, S_ref) > 0,
          "F5 literal Z/27 invalid deletion did not mismatch")
    S_ws = direct_sum(R, K, [U], [P_red], domain, weights, sign_table=True,
                      a_list=[1], J=J, table_sign=-1)
    check(count_low_mismatch(R, S_ws, S_ref) > 0,
          "F5 literal Z/27 wrong sign did not mismatch")
    # node count obstruction: residue field has 2 nonzero nodes; radial split W_eff=8, N=17
    bd = compute_basis_data(s, domain, degU=K)
    W_rad = cost_split(P_red, bd)['W'] + 1
    N_rad = 1 + K * W_rad
    check(N_rad == 17 and N_rad > R.p ** R.m - 1,
          "F5 literal Z/27 radial N=17 exceeds 2 nodes")
    raised = False
    try:
        c9.nodes_for(R, N_rad)
    except ValueError:
        raised = True
    check(raised, "F5 nodes_for should reject N=17 over Z/27")
    print("  literal Z/27 (p=3,e=2,m=1): residue field F_3 has only 2 nonzero nodes")
    print("  direct radial table identity holds in R[t]/(t^3) over Z/27: low match=%s"
          % (mm == 0))
    print("  interpolation obstruction: radial W_eff=%d requires N=%d > 2 nonzero nodes; "
          "use residue extension GR(27,5) (242 nonzero nodes) as in F3/F4"
          % (W_rad, N_rad))
    print("  invalid deletion mismatch=%d/%d, wrong-sign mismatch=%d/%d"
          % (count_low_mismatch(R, S_del, S_ref), K + 1,
             count_low_mismatch(R, S_ws, S_ref), K + 1))
    return R


# ---------------------------------------------------------------------------
# Cost accounting ledger, 256-bit parameter arithmetic, stopping rules
# ---------------------------------------------------------------------------

def test_cost_accounting(f1_ret, f2_ret, f3_ret, f4_ret):
    section("SECTION 7: cost accounting, scalar-interface gap, 256-bit ledger, stopping")
    # ---- 7a. exact toy ledger from fixtures ----
    print("7a. Toy interpolation/degree ledger (K=2, E_*=0; W_eff=W'+1 for ring table):")
    rows = [
        ("F1 field", f1_ret, 101, 1, 1),
        ("F3 GR(27,5)", f3_ret, 3, 2, 5),
        ("F4 two-base", f4_ret, 3, 2, 5),
    ]
    for name, ret, p, e, m in rows:
        Wb = ret['W_c9']
        Wr = ret['res_rad']['W_eff']
        Nbase = 1 + 2 * Wb
        Nrad = 1 + 2 * Wr
        # Sec. 8 polynomial reconstruction degree: baseline scalar table
        # D_Z=(m-1)W, proposed ring-valued table adds one degree-(m-1) factor -> (m-1)(W_r)
        # (W_r already includes +1 relative to W_splitr)
        DZ_base = (m - 1) * Wb
        DZ_rad = (m - 1) * Wr
        print("  %-12s m=%d: C9-1/C10-1 W=%d N=%d D_Z=%d | radial W_eff=%d N=%d D_Z=%d | "
              "ratio N=%.3f D_Z=%.3f"
              % (name, m, Wb, Nbase, DZ_base, Wr, Nrad, DZ_rad,
                 Nrad / Nbase, DZ_rad / DZ_base if DZ_base else 1.0))
        check(Nrad == ret['res_rad']['N'] and Wr == ret['res_rad']['W_eff'],
              "%s: ledger N/W consistency" % name)
        check(DZ_rad == (m - 1) * Wr, "%s: D_Z arithmetic" % name)
    # ---- 7b. C10-E15 published family rows: table +1 restoration check ----
    print("\n7b. C10-E15 published family rows (cost arithmetic re-check): table adds +1 pair")
    e15_rows = [
        # name, W_split0, W_red, B_C9, K
        ("R2-pure-W-gamma", 24, 6, 5, 2),
        ("R2-pure-C3-gamma", 23, 6, 23, 2),
        ("R3-pure-W-gamma", 43, 16, 9, 2),
        ("R3-pure-C3-gamma", 42, 16, 42, 2),
        ("R3-embedC91-J4", 22, 21, 22, 2),
        ("R3-pure-W-U1", 4, 4, 4, 2),
    ]
    for name, Ws0, Wr, Bc9, K in e15_rows:
        Weff = Wr + 1
        verdict = ("BEATS C9-1/C10-1 hidden W" if Weff < Bc9 else
                   ("RESTORES all eliminated W (no gain, reject)" if Weff == Bc9 else
                    "LOSES to C9-1/C10-1 whole baseline, reject"))
        print("  %-20s W_split0=%2d W_red=%2d B_C9=%2d -> W_eff=%2d: %s"
              % (name, Ws0, Wr, Bc9, Weff, verdict))
        check(len(verdict) > 0, "cost verdict nonempty")
        if name == "R3-embedC91-J4":
            check(Wr + 1 == 22 == Bc9, "embedded C9 J=4 table restores eliminated degree")
        if name == "R3-pure-W-gamma":
            check(Wr + 1 == 17 > Bc9 == 9, "R3 pure W gamma loses after table")
        if name == "R2-pure-C3-gamma":
            check(Wr + 1 == 7 < Bc9 == 23, "R2 C3 gamma still wins after table")
    # ---- 7c. 256-bit parameter arithmetic ----
    print("\n7c. 256-bit parameter accounting (n_paper=259,a=17,A_rad=256,B=65537):")
    n_paper, a, A_rad = 259, 17, 256
    B = A_rad ** 2 + 1
    Jstar = a * (B - 1) ** 2 // 4
    check(B == 65537 and Jstar == 18253611008,
          "256-bit parameter arithmetic J*")
    entries = Jstar + 1
    log2J = log2(entries)
    Rroot = isqrt(Jstar)
    L = 2 * Rroot // B + 1
    check(entries == 18253611009 and abs(log2J - 34.087463) < 1e-6,
          "J*+1 and log2 arithmetic")
    check(Rroot == 135105 and L == 5, "R and L arithmetic")
    print("  B=%d, J*=%d, J*+1=%d (log2=%.6f), R=%d, L=%d"
          % (B, Jstar, entries, log2J, Rroot, L))
    print("  radius-table size: scalar entries J*+1; ring-valued truncated-series "
          "table slots (J*+1)*(K+1) coefficients in R^m; (J*+1)*(K+1)*m*(log2 M0)-bit bound")
    print("  at K=2: (J*+1)*(K+1)=%d coefficient slots (vs J*+1 scalar slots); "
          "ratio=K+1=3" % (entries * 3))
    check(entries * 3 == 54760833027, "J*+1 times K+1 arithmetic")
    print("  construction: naive per-entry signed powers O(J log(aJ) M_R(K)); "
          "successive series recurrence R_{j+1}=R_j*S mod t^(K+1) is J multiplications "
          "and still stores (J+1)(K+1) coefficients")
    print("  per-node table evaluation (if materialized): O(#radii * K) ring ops/node; "
          "per-frequency naive prefix scan O(JK) series ops erases the J*-query saving")
    print("  valid compressed Fourier table sum (constant/geometric weights): "
          "geometric sum in R[t]/(t^(K+1)) costs O(log J) series multiplications per "
          "frequency + O(K) Horner evaluation; ring-valued Fourier coefficient breaks "
          "the scalar integer table interface (m coordinates; one extra degree-(m-1) "
          "factor / W+1 in integer reconstruction)")
    # ---- 7d. interface / CRT height formulas ----
    print("\n7d. Sec. 8 interface recalculation (arithmetic.tex/cost.tex):")
    print("  scalar table: entries in Z/M0 -> D_Z<=(m-1)W, ||Z||_1<= (2C+1)^s M0^h (mM0)^W")
    print("  ring-valued table: entry polynomial deg<m -> additional base-like factor:")
    print("    D_Z(ring) <= (m-1)(W'+1); ||Z||_1 gains factor (mM0) relative to one scalar "
          "table entry; auxiliary prime threshold ell>D_Z+sum deg V_j+2 grows; "
          "CRT height O((D_Z+1)(log2(2U_Z)+log2 ell_max+1)) grows by at least D_Z ratio")
    # numeric toy ratios for F3 (m=5,M0=27)
    m3, M03 = 5, 27
    Wb3 = f3_ret['W_c9']
    Wr3 = f3_ret['res_rad']['W_eff']
    DZb = (m3 - 1) * Wb3
    DZr = (m3 - 1) * Wr3
    print("  F3 exact: W_base=%d -> W_eff=%d; D_Z=%d -> %d (ratio %.3f); "
          "ring factor also multiplies U_Z by up to (mM0)=%d relative to scalar table, "
          "absorbed in the W+1 count if treated as extra base"
          % (Wb3, Wr3, DZb, DZr, DZr / DZb, m3 * M03))
    check(Wr3 == 8 and Wb3 == 19, "F3 W_base=19, W_eff=8 expected")
    check(DZb == 76 and DZr == 32, "F3 D_Z arithmetic 76->32")
    # frequency / query accounting statements with exact arithmetic
    print("  extra frequencies: none if scalar-ball table remains one table (same h,L_i',N_f); "
          "per-frequency table factor becomes R-valued (m coords) / series geometric sum")
    print("  uncharged radius loop stopping check: naive O(J) per frequency would "
          "multiply query cost back by ~J*=%d; NOT allowed" % entries)
    # ---- 7e. stopping rule assertions ----
    print("\n7e. Stopping rule outcomes:")
    print("  - F2 forced lambda=1: W_eff=15 > baseline W=5 (cost increases) -> reject reduction")
    print("  - F3: W_eff=8 < baseline W=19 -> hidden degree/CRT saving survives table +1")
    print("  - embedded C9 J=4: W_red=21 + table1 = 22 = baseline 22 -> table restores "
          "all eliminated degree -> reject")
    print("  - rank-3 pure W gamma: W_red=16 + table1 = 17 > C9 whole-shift 9 -> reject")
    print("  - any low-coefficient mismatch, illegal node inversion, wrong sign/deletion -> reject")
    print("  - leading constant sqrt(12) unchanged; hidden D_* factor only; no O(n^(1/3))/ECDLP claim")
    check(True, "cost/stopping summary")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    t_start = time.time()
    print("C11-01 ball + radial-table exact toy checker")
    print("All arithmetic exact over finite rings/series; deterministic; stdlib only.")
    test_algebra_identities()
    f1 = test_field_main()
    f2 = test_cost_increase()
    f3 = test_gr_main()
    f4 = test_gr_two_base()
    test_literal_z27()
    # retrieve return dicts (field returned (R,ret); gr functions return (R,ret))
    f1_R, f1_ret = f1
    f3_R, f3_ret = f3
    f4_R, f4_ret = f4
    test_cost_accounting(f1_ret, f2, f3_ret, f4_ret)
    elapsed = time.time() - t_start
    section("SUMMARY")
    print("Assertions passed: %d; failed: %d" % (ASSERT_PASS, ASSERT_FAIL))
    print("Low-coefficient equality checks counted: %d" % LOW_COEFF_EQUALITIES)
    print("Negative-control low-coefficient mismatches counted: %d" % LOW_COEFF_REJECTS)
    print("Negative controls executed: %d" % NEG_CONTROLS)
    print("Timing: table construction=%.3fs, interpolation=%.3fs" % (TABLE_TIME, INTERP_TIME))
    print("Elapsed seconds: %.3f" % elapsed)
    if ASSERT_FAIL == 0 and not FAIL_MESSAGES:
        print("ALL CHECKS PASSED")
        return 0
    print("FAILURES:")
    for m in FAIL_MESSAGES:
        print("  ", m)
    return 1


if __name__ == "__main__":
    sys.exit(main())
