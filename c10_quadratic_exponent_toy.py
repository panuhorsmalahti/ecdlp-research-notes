#!/usr/bin/env python3
"""
c10_quadratic_exponent_toy.py

Exact feasibility / optimization study for C10 Idea 15:
reducing quadratic unit exponents modulo the exact sphere constraint
sum_i x_i^2 = J before Zhang Section-7 interpolation, compared with the
C9-1 optimized baseline.

Deterministic; standard library only (reuses exact ring/interpolation
utilities from codex9_interpolation_check.py without modifying it).
Runtime target: < 2 minutes.

Sections:
  1. Algebra: integral quadratic basis, finite differences, coordinate shifts,
     exact-sphere identity, D_v checks for ranks 1/2/3.
  2. Actual exponent families from Example 3.3 chain, rank1/2/3 nets and
     quotients, C9-1 pair families, controls; integral lambda breakpoint
     optimization; coefficient bit-growth metrics; comparison with C9-1.
  3. Exhaustive small coefficient grid statistics.
  4. Exact interpolation coefficient tests over Z/289 and GR(27,5)
     (including D' != 1 late-division, signed difference/off-support,
     off-sphere and premature-support negative controls).
  5. Ball-aggregation interaction checks.
"""

import sys
import time
from math import isqrt, gcd
from fractions import Fraction
from itertools import product

sys.path.insert(0, ".")
import codex9_interpolation_check as c9


# ---------------------------------------------------------------------------
# Global counters / timing
# ---------------------------------------------------------------------------

ASSERT_PASS = 0
ASSERT_FAIL = 0
FAIL_MESSAGES = []
OPT_CANDIDATES_EVALUATED = 0
FAMILIES_OPTIMIZED = 0
LOW_COEFF_CHECKS = 0
OPT_TIME = 0.0
INTERP_TIME = 0.0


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
# Polynomials in the integral quadratic basis
#   1, z_i, binom(z_i,2), z_i z_j (i<j)
# Keys: ('1',), ('z',i), ('b',i), ('c',i,j).  Coefficients are ints.
# ---------------------------------------------------------------------------

def key_sort(k):
    typ = k[0]
    order = {'1': 0, 'z': 1, 'b': 2, 'c': 3}[typ]
    return (order,) + tuple(k[1:])


def basis_keys(s):
    ks = [('1',)]
    ks += [('z', i) for i in range(s)]
    ks += [('b', i) for i in range(s)]
    ks += [('c', i, j) for i in range(s) for j in range(i + 1, s)]
    return ks


def p_clean(d):
    return {k: int(v) for k, v in d.items() if int(v) != 0}


def p_add(a, b, scale_b=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + scale_b * v
    return p_clean(out)


def p_sub(a, b):
    return p_add(a, b, -1)


def p_scale(a, c):
    return p_clean({k: v * c for k, v in a.items()})


def p_const(c):
    return p_clean({('1',): c})


def p_is_zero(a):
    return len(p_clean(a)) == 0


def p_basis(key):
    return {key: 1}


def p_eval(d, z):
    tot = 0
    for k, v in d.items():
        if k[0] == '1':
            tot += v
        elif k[0] == 'z':
            tot += v * z[k[1]]
        elif k[0] == 'b':
            i = k[1]
            tot += v * (z[i] * (z[i] - 1) // 2)
        else:
            tot += v * z[k[1]] * z[k[2]]
    return tot


# Affine functions: list [c, a_0, ..., a_{s-1}]

def aff_const(s, c):
    return [int(c)] + [0] * s


def aff_var(s, i, coef=1, const=0):
    a = [0] * (s + 1)
    a[0] = int(const)
    a[i + 1] = int(coef)
    return a


def aff_add(*args):
    s = len(args[0]) - 1
    out = [0] * (s + 1)
    for a in args:
        for i in range(s + 1):
            out[i] += a[i]
    return out


def aff_sub(a, b):
    return [x - y for x, y in zip(a, b)]


def aff_scale(a, c):
    return [int(c) * x for x in a]


def aff_to_poly(a):
    out = {}
    if a[0]:
        out[('1',)] = a[0]
    for i, coef in enumerate(a[1:]):
        if coef:
            out[('z', i)] = coef
    return p_clean(out)


def aff_mul_quad(A, B):
    """Exact product of two affine functions as an integral-basis quadratic."""
    s = len(A) - 1
    out = {}
    out[('1',)] = A[0] * B[0]
    for i in range(s):
        out[('z', i)] = out.get(('z', i), 0) + A[0] * B[i + 1] + B[0] * A[i + 1]
    for i in range(s):
        diag = A[i + 1] * B[i + 1]
        if diag:
            out[('b', i)] = out.get(('b', i), 0) + 2 * diag
            out[('z', i)] = out.get(('z', i), 0) + diag
        for j in range(i + 1, s):
            coef = A[i + 1] * B[j + 1] + A[j + 1] * B[i + 1]
            if coef:
                out[('c', i, j)] = out.get(('c', i, j), 0) + coef
    return p_clean(out)


def T_aff(A):
    """binom(A,2) = A(A-1)/2 for an integer affine function A."""
    s = len(A) - 1
    prod = aff_mul_quad(A, aff_sub(A, aff_const(s, 1)))
    for k, v in prod.items():
        if v % 2 != 0:
            raise ValueError("T_aff: non-even coefficient %r" % (prod,))
    return p_clean({k: v // 2 for k, v in prod.items()})


def finite_diff_coeffs(func, s):
    """Coefficients in 1, z_i, binom(z_i,2), z_i z_j via finite differences."""
    zero = tuple([0] * s)
    e = []
    for i in range(s):
        v = [0] * s
        v[i] = 1
        e.append(tuple(v))
    f0 = func(zero)
    out = {('1',): f0}
    vals_e = []
    for i in range(s):
        fi = func(e[i])
        vals_e.append(fi)
        out[('z', i)] = out.get(('z', i), 0) + fi - f0
    for i in range(s):
        two = list(e[i])
        two[i] = 2
        f2 = func(tuple(two))
        d = f2 - 2 * vals_e[i] + f0
        if d:
            out[('b', i)] = out.get(('b', i), 0) + d
    for i in range(s):
        for j in range(i + 1, s):
            esum = tuple(e[i][t] + e[j][t] for t in range(s))
            fij = func(esum)
            c = fij - vals_e[i] - vals_e[j] + f0
            if c:
                out[('c', i, j)] = out.get(('c', i, j), 0) + c
    return p_clean(out)


def q_identity_poly(s, k, J, a):
    """Integral-basis coefficients of sum_{i<k}(z_i-a_i)^2 - J."""
    out = {}
    a2 = sum(x * x for x in a[:k])
    out[('1',)] = a2 - J
    for i in range(k):
        out[('z', i)] = 1 - 2 * a[i]
        out[('b', i)] = 2
    return p_clean(out)


def q_shifted_identity(s, k, J, a):
    """Identity for exact sphere of x where z_i = x_i + a_i, i<k."""
    return q_identity_poly(s, k, J, a)


# Domain construction

def sphere_points(k, J):
    R = isqrt(J)
    pts = []
    for x in product(range(-R, R + 1), repeat=k):
        if sum(t * t for t in x) == J:
            pts.append(x)
    return pts


def make_sphere_domain(k, J, a, extra_ranges):
    """z = x + a on the first k coordinates (x on exact sphere J);
    remaining coordinates range independently over extra_ranges."""
    s = k + len(extra_ranges)
    pts_x = sphere_points(k, J)
    dom = []
    if extra_ranges:
        for ex in product(*[range(lo, hi + 1) for (lo, hi) in extra_ranges]):
            for x in pts_x:
                z = tuple(x[i] + a[i] for i in range(k)) + tuple(ex)
                dom.append(z)
    else:
        for x in pts_x:
            z = tuple(x[i] + a[i] for i in range(k))
            dom.append(z)
    return dom


def box_domain(ranges):
    return [tuple(p) for p in product(*[range(lo, hi + 1) for (lo, hi) in ranges])]


def basis_eval_key(key, z):
    if key[0] == '1':
        return 1
    if key[0] == 'z':
        return z[key[1]]
    if key[0] == 'b':
        i = key[1]
        return z[i] * (z[i] - 1) // 2
    return z[key[1]] * z[key[2]]


def compute_basis_data(s, domain, degU=2):
    data = {}
    for key in basis_keys(s):
        vals = [basis_eval_key(key, z) for z in domain]
        l, u = min(vals), max(vals)
        sh = max(0, 1 - l)
        w = u + sh
        min_exp = l + sh
        if min_exp < 1:
            raise ValueError("positivity failure for basis key %r" % (key,))
        data[key] = {'l': l, 'u': u, 's': sh, 'w': w, 'deg': degU * w,
                     'min_pos': min_exp}
    return data


def coeff_bit_metrics(coeffs):
    vals = [abs(int(v)) for v in coeffs.values() if v != 0]
    if not vals:
        return {'n': 0, 'max_abs': 0, 'max_bits': 0, 'sum_bits': 0,
                'pow_cost': 0, 'neg': 0}
    def pc(n):
        if n <= 1:
            return 0
        return (n.bit_length() - 1) + (bin(n).count("1") - 1)
    return {
        'n': len(vals),
        'max_abs': max(vals),
        'max_bits': max(v.bit_length() for v in vals),
        'sum_bits': sum(v.bit_length() for v in vals),
        'pow_cost': sum(pc(v) for v in vals),
        'neg': sum(1 for v in coeffs.values() if v < 0),
    }


def cost_split(coeffs, basis_data, s):
    active = [k for k in basis_keys(s) if coeffs.get(k, 0) != 0]
    W = sum(basis_data[k]['w'] for k in active)
    deg = sum(basis_data[k]['deg'] for k in active)
    return {'active': active, 'W': W, 'deg': deg, 'n_pairs': len(active),
            'bits': coeff_bit_metrics(coeffs)}


def cost_whole(poly, domain, degU=2):
    if p_is_zero(poly):
        return {'l': 0, 'u': 0, 'W_shift': 0, 'deg_shift': 0,
                'W_pub': 0, 'deg_pub': 0, 'constant': True}
    vals = [p_eval(poly, z) for z in domain]
    l, u = min(vals), max(vals)
    W_pub = u + max(0, 1 - l)
    W_shift = u - l + 1  # s = 1-l always gives exponent in [1, W+1]
    return {'l': l, 'u': u, 'W_pub': W_pub, 'deg_pub': degU * W_pub,
            'W_shift': W_shift, 'deg_shift': degU * W_shift,
            'constant': (l == u)}


def frac_str(num, den):
    f = Fraction(num, den)
    return str(f.numerator) if f.denominator == 1 else "%d/%d" % (f.numerator, f.denominator)


def optimize_lambda(poly, qpoly, s, basis_data, degU=2):
    """Exact breakpoint search over integer lambda for basis-split cost.

    Also evaluates a weighted L1 coefficient proxy (piecewise-linear convex)
    whose optimum lies near integer breakpoints c_j/q_j.
    """
    global OPT_CANDIDATES_EVALUATED, OPT_TIME
    t0 = time.time()
    keys = basis_keys(s)
    c0 = [poly.get(k, 0) for k in keys]
    q = [qpoly.get(k, 0) for k in keys]
    weights_w = [basis_data[k]['w'] for k in keys]
    weights_deg = [basis_data[k]['deg'] for k in keys]
    int_breaks = set([0])
    all_breaks_frac = []
    for ci, qi in zip(c0, q):
        if qi != 0:
            fr = Fraction(ci, qi)
            all_breaks_frac.append(fr)
            if ci % qi == 0:
                int_breaks.add(ci // qi)
    all_breaks_frac = sorted(set(all_breaks_frac))

    def eval_lam(lam):
        global OPT_CANDIDATES_EVALUATED
        OPT_CANDIDATES_EVALUATED += 1
        coeffs = {}
        for k, ci, qi in zip(keys, c0, q):
            val = ci - lam * qi
            if val != 0:
                coeffs[k] = val
        W = sum(weights_w[i] for i, k in enumerate(keys) if coeffs.get(k, 0) != 0)
        deg = sum(weights_deg[i] for i, k in enumerate(keys) if coeffs.get(k, 0) != 0)
        bits = coeff_bit_metrics(coeffs)
        active = [k for k in keys if coeffs.get(k, 0) != 0]
        return {'lam': lam, 'coeffs': coeffs, 'W': W, 'deg': deg, 'bits': bits,
                'active': active}

    candidates = sorted(int_breaks)
    evals = [eval_lam(l) for l in candidates]
    # Primary: degree, W, coefficient bit proxy, |lambda|, lambda
    best = min(evals, key=lambda e: (e['deg'], e['W'], e['bits']['sum_bits'],
                                     abs(e['lam']), e['lam']))
    # Integer minimizers tied on primary cost
    tied_best = sorted([e['lam'] for e in evals
                        if (e['deg'], e['W']) == (best['deg'], best['W'])])
    # Piecewise-linear weighted L1 coefficient objective:
    # sum_i w_i |c_i - lambda q_i|, convex; candidate integer min at
    # floor/ceil of breakpoints.
    l1_cands = set([0])
    for fr in all_breaks_frac:
        l1_cands.add(fr.numerator // fr.denominator)
        l1_cands.add(-((-fr.numerator) // fr.denominator))
    def l1_val(lam):
        return sum(w * abs(ci - lam * qi) for w, ci, qi in zip(weights_w, c0, q))
    l1_best_lam = min(sorted(l1_cands), key=lambda l: (l1_val(l), abs(l), l))
    l1_best_val = l1_val(l1_best_lam)
    dt = time.time() - t0
    OPT_TIME += dt
    return {
        'keys': keys, 'c0': c0, 'q': q,
        'int_breaks': candidates,
        'frac_breaks': [str(fr.numerator) if fr.denominator == 1 else "%d/%d" % (fr.numerator, fr.denominator) for fr in all_breaks_frac],
        'evals': evals,
        'best': best, 'tied_best': tied_best,
        'l1_best_lam': l1_best_lam, 'l1_best_val': l1_best_val,
        'l1_at_best_l1': eval_lam(l1_best_lam),
        'time': dt,
    }


def coeffs_from_poly(poly):
    return {k: v for k, v in sorted(p_clean(poly).items(), key=lambda kv: key_sort(kv[0]))}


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


def matrix_rows_string(names, polys, s):
    keys = basis_keys(s)
    hdr = "%-26s" % "family" + "".join("%8s" % (
        "1" if k[0] == '1' else ("z%d" % (k[1] + 1) if k[0] == 'z'
               else ("b%d" % (k[1] + 1) if k[0] == 'b' else "c%d%d" % (k[1] + 1, k[2] + 1)))
    ) for k in keys)
    lines = [hdr]
    for nm, poly in zip(names, polys):
        row = "%-26s" % nm
        for k in keys:
            row += "%8d" % poly.get(k, 0)
        lines.append(row)
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Net / Tate exponent builders
# A_j(v)=2 v_j^2 - v_j sum_i v_i, B_ij(v)=v_i v_j,
# D_v=sum A_j + sum B_ij = (3 sum v_j^2 - (sum v_j)^2)/2.
# W_v prefactor bases: gammaLambda^{D_v-1} prod U_j^{T_{v_j}}
# C_{b,v} prefactor bases: gammaLambda^{(b^2-1)D_v} prod U_j^{T_{b v_j}-T_{v_j}}
# ---------------------------------------------------------------------------

def D_v_poly(v_affs):
    s = len(v_affs[0]) - 1
    S = aff_add(*v_affs)
    D = {}
    for vj in v_affs:
        Aj = p_add(p_scale(aff_mul_quad(vj, vj), 2), p_scale(aff_mul_quad(vj, S), -1))
        D = p_add(D, Aj)
    for i in range(len(v_affs)):
        for j in range(i + 1, len(v_affs)):
            D = p_add(D, aff_mul_quad(v_affs[i], v_affs[j]))
    return D


def D_v_int(v):
    s = len(v)
    return (3 * sum(x * x for x in v) - sum(v) ** 2) // 2


def W_exponents(v_affs, mult, rank):
    """Return list [P_gamma, P_U1, ..., P_Ur] for W_v^mult."""
    D = D_v_poly(v_affs)
    Pgam = p_scale(p_sub(D, p_const(1)), mult)
    out = [Pgam]
    for j in range(rank):
        out.append(p_scale(T_aff(v_affs[j]), mult))
    return out


def C_exponents(v_affs, b, rank):
    """Return list [P_gamma, P_U1, ..., P_Ur] for quotient C_{b,v}."""
    D = D_v_poly(v_affs)
    Pgam = p_scale(D, b * b - 1)
    out = [Pgam]
    for j in range(rank):
        vj = v_affs[j]
        bvj = aff_scale(vj, b)
        out.append(p_sub(T_aff(bvj), T_aff(vj)))
    return out


def add_exponent_lists(a, b):
    n = len(a)
    return [p_add(a[i], b[i]) for i in range(n)]


def zero_exponents(rank):
    return [{} for _ in range(rank + 1)]


def chain_term_exponents(v_affs, rank, endpoints, e_index=0, term_j=None):
    """Tate unit-base exponents for Omega(v) terms of the chain.

    Returns list of (j, base_names, exponent_polys) for one or all j.
    e = e_{e_index} in Z^rank.
    """
    t = len(endpoints) - 1
    b_list = [endpoints[j + 1] - endpoints[j] for j in range(t)]
    s = len(v_affs[0]) - 1
    names = ["gammaLambda"] + ["U%d" % (j + 1) for j in range(rank)]
    results = []
    for j in range(t):
        if term_j is not None and j != term_j:
            continue
        exps = zero_exponents(rank)
        b = b_list[j]
        # C_{b_j, v}
        exps = add_exponent_lists(exps, C_exponents(v_affs, b, rank))
        # W_{(A_{j+1}+A_j) v + 2e}
        coeff = endpoints[j + 1] + endpoints[j]
        v_factor = [aff_scale(v, coeff) for v in v_affs]
        v_factor[e_index] = aff_add(v_factor[e_index], aff_const(s, 2))
        exps = add_exponent_lists(exps, W_exponents(v_factor, 1, rank))
        # W_{A_h v + e}^2 for h != j,j+1
        for h in range(t + 1):
            if h == j or h == j + 1:
                continue
            v_h = [aff_scale(v, endpoints[h]) for v in v_affs]
            v_h[e_index] = aff_add(v_h[e_index], aff_const(s, 1))
            exps = add_exponent_lists(exps, W_exponents(v_h, 2, rank))
        results.append((j, names, exps))
    return results


# ---------------------------------------------------------------------------
# SECTION 1: Algebra checks
# ---------------------------------------------------------------------------

def test_algebra():
    section("SECTION 1: integral quadratic basis, coordinate shifts, exact sphere, D_v")

    # (1a) Finite-difference extraction and uniqueness
    print("1a. Integral basis extraction via finite differences at 0,e_i,2e_i,e_i+e_j")
    for s in (1, 2, 3):
        # deterministic sample quadratics built from affine products/binoms
        for seed in range(4):
            v = [aff_var(s, i, coef=(i + 1 + seed) * (1 if (i + seed) % 2 == 0 else -1),
                         const=seed - i) for i in range(s)]
            P = {}
            for i in range(s):
                P = p_add(P, aff_mul_quad(v[i], v[i]), 1)
                P = p_add(P, T_aff(v[(i + seed) % s]), 1)
                if s >= 2:
                    P = p_add(P, aff_mul_quad(v[i], v[(i + 1) % s]), 1)
            fd = finite_diff_coeffs(lambda z, P=P: p_eval(P, z), s)
            check(fd == p_clean(P), f"finite-diff mismatch s={s} seed={seed}")
            # reconstruct on sample points
            for z in product(range(-2, 3), repeat=s):
                if sum(abs(t) for t in z) <= 3:
                    check(p_eval(fd, z) == p_eval(P, z),
                          f"finite-diff reconstruction s={s} z={z}")
    print("    finite-difference extraction verified for s=1,2,3 (4 quadratics each)")

    # (1b) Coordinate shift and exact sphere identity
    print("1b. Coordinate shift z_i = x_i + a_i; identity q(a,J) in integral basis")
    check(q_identity_poly(3, 2, 5, [0, 0]) == {('1',): -5, ('z', 0): 1, ('z', 1): 1,
                                               ('b', 0): 2, ('b', 1): 2},
          "unshifted identity coefficients")
    check(q_identity_poly(3, 2, 5, [1, -1]) == {('1',): 2 - 5, ('z', 0): -1, ('z', 1): 3,
                                                ('b', 0): 2, ('b', 1): 2},
          "shifted identity coefficients a=(1,-1)")
    shift_cases = [
        (1, 4, 1, [0]), (1, 4, 1, [1]), (1, 4, 1, [-2]),
        (2, 5, 2, [0, 0]), (2, 5, 2, [1, 0]), (2, 5, 2, [1, -2]),
        (3, 6, 3, [0, 0, 0]), (3, 6, 3, [1, 0, 0]), (3, 6, 3, [1, -1, 2]),
        (2, 10, 2, [0, 3]),
    ]
    for (k, J, s, a) in shift_cases:
        q = q_identity_poly(s, k, J, a)
        dom = make_sphere_domain(k, J, a[:k], [])
        check(len(dom) > 0, f"sphere domain nonempty k={k} J={J}")
        allzero = all(p_eval(q, z) == 0 for z in dom)
        check(allzero, f"identity q(a,J) zero on shifted sphere k={k} J={J} a={a}")
        # Compare q values with explicit sum (z_i-a_i)^2 - J on a box
        for z in product(range(-3, 4), repeat=s):
            if len(z) > 3:
                continue
            explicit = sum((z[i] - a[i]) ** 2 for i in range(k)) - J
            check(p_eval(q, z) == explicit, f"q explicit mismatch k={k} J={J} a={a} z={z}")
    print("    q(a,J) verified on shifted exact spheres and against explicit formula")

    # (1c) Subtracting lambda*q preserves values on exact sphere, changes off-sphere
    print("1c. P' = P - lambda*q: equality on exact sphere; off-sphere control")
    samples = []
    # rank1 P=x^2-1 on k=1,J=4
    x1 = aff_var(1, 0)
    P_r1 = p_sub(aff_mul_quad(x1, x1), p_const(1))
    samples.append((1, 4, 1, [0], P_r1))
    # rank2 D_v-1 with v=(x1,x2), k=2,J=5
    z1 = aff_var(2, 0); z2 = aff_var(2, 1)
    D2 = D_v_poly([z1, z2])
    samples.append((2, 5, 2, [0, 0], p_sub(D2, p_const(1))))
    # arbitrary quadratic with cross/linear on k=3,J=6, shift a=(1,0,-1)
    s3 = 3
    w1 = aff_var(3, 0); w2 = aff_var(3, 1); w3 = aff_var(3, 2)
    P_arb = p_add(aff_mul_quad(aff_add(w1, aff_const(3, 1)), aff_add(w2, aff_const(3, -2))), {})
    P_arb = p_add(P_arb, T_aff(aff_add(w3, aff_const(3, 1))), 1)
    samples.append((3, 6, 3, [1, 0, -1], P_arb))
    for (k, J, s, a, P) in samples:
        q = q_identity_poly(s, k, J, a)
        dom = make_sphere_domain(k, J, a[:k], [])
        for lam in (-3, -1, 0, 1, 2, 5):
            P2 = p_sub(P, p_scale(q, lam))
            eq = all(p_eval(P2, z) == p_eval(P, z) for z in dom)
            check(eq, f"sphere equality failed lam={lam} k={k} J={J} a={a}")
        # off-sphere points near sphere (norm^2 != J in x coords)
        off_changed = 0
        off_total = 0
        R = isqrt(J) + 1
        for x in product(range(-R, R + 1), repeat=k):
            if sum(t * t for t in x) == J:
                continue
            z = tuple(x[i] + a[i] for i in range(k))
            off_total += 1
            P2 = p_sub(P, q)  # lambda=1
            if p_eval(P2, z) != p_eval(P, z):
                off_changed += 1
        check(off_changed > 0, f"off-sphere control did not change k={k} J={J}")
        print(f"    k={k},J={J},a={a}: sphere equality for 6 lambdas; off-sphere changed "
              f"{off_changed}/{off_total} box points at lambda=1")
    # Coefficient update signs
    print("    coefficient update under P' = P - lambda*q:")
    print("      const: c0' = c0 - lambda*(sum a_i^2 - J) = c0 + lambda*(J - ||a||^2)")
    print("      linear z_i (i<k): c_i' = c_i - lambda*(1 - 2a_i)")
    print("      binom(z_i,2) (i<k): d_i' = d_i - 2*lambda")
    print("      cross z_i z_j: unchanged")

    # (1d) Uniform C^2 basis bounds and C9-1 positivity / degree formulas
    print("1d. Uniform |z_i|<=C basis bounds |B_j|<=C^2, J0=C^2+1, positivity")
    for C in (1, 2, 3, 5):
        J0 = C * C + 1
        for s in (1, 2, 3):
            for key in basis_keys(s):
                mx = 0
                for z in box_domain([(-C, C)] * s):
                    mx = max(mx, abs(basis_eval_key(key, z)))
                check(mx <= C * C, f"basis bound C^2 failed key={key} C={C}")
        # test old/new degree formula on sample bound pairs
        check(J0 == C * C + 1, "J0 definition")
    print("    |B_j(z)|<=C^2 verified for all basis keys, C=1,2,3,5; J0=C^2+1")
    # positivity of s=max(0,1-l) for all keys on sample domains
    for (k, J, s, a) in [(1, 4, 1, [0]), (2, 5, 2, [0, 0]), (3, 6, 3, [0, 0, 0])]:
        dom = make_sphere_domain(k, J, a, [])
        bd = compute_basis_data(s, dom, degU=2)
        for key, dat in bd.items():
            vals = [basis_eval_key(key, z) + dat['s'] for z in dom]
            check(min(vals) >= 1, f"positivity min>=1 failed key={key}")
            check(min(vals) == dat['min_pos'], "min_pos bookkeeping")
    print("    shifted basis exponents B_j+s_j satisfy min>=1 on full domains")

    # (1e) D_v identities, D_v=1 support, rank 3 radical
    print("1e. D_v dependence and D_v=1 support (ranks 1,2,3; rank4 control)")
    for rank in (1, 2, 3, 4):
        for v in product(range(-2, 3), repeat=rank):
            # direct A_j, B_ij
            S = sum(v)
            D_direct = sum(2 * v[j] * v[j] - v[j] * S for j in range(rank)) + \
                sum(v[i] * v[j] for i in range(rank) for j in range(i + 1, rank))
            D_form = (3 * sum(x * x for x in v) - S * S) // 2
            if D_direct != D_form:
                check(False, f"D_v mismatch rank={rank} v={v}")
            # check polynomial builder for affine constant index v
            v_affs = [aff_var(rank, 0, coef=0, const=v[j]) for j in range(rank)]
            Dp = D_v_poly(v_affs)
            if p_eval(Dp, tuple([0] * rank)) != D_direct:
                check(False, f"D_v_poly mismatch rank={rank} v={v}")
    check(True, "D_v direct/quadratic-form/poly checks passed")
    d1_sets = {}
    for rank in (1, 2, 3):
        sols = []
        for v in product(range(-2, 3), repeat=rank):
            if D_v_int(v) == 1:
                sols.append(v)
        d1_sets[rank] = sols
        print(f"    rank {rank}: D_v=1 vectors in [-2,2]^{rank}: {sols}")
        check(len(sols) > 0, f"D_v=1 solutions exist rank={rank}")
    check(set(d1_sets[1]) == {(-1,), (1,)}, "rank1 D_v=1 set")
    expected_r2 = set()
    for v in [(-1, 0), (1, 0), (0, -1), (0, 1), (1, 1), (-1, -1)]:
        expected_r2.add(v)
    check(set(d1_sets[2]) == expected_r2, "rank2 D_v=1 set")
    check(len(d1_sets[3]) == 24, "rank3 D_v=1 count in [-2,2]^3 is 24 (diagonal translates)")
    # D_v=0 rank3 diagonal line; D_v<0 rank4 control
    zeros_r3 = [v for v in product(range(-2, 3), repeat=3) if D_v_int(v) == 0 and v != (0, 0, 0)]
    check(all(v[0] == v[1] == v[2] for v in zeros_r3) and len(zeros_r3) == 4,
          "rank3 nonzero D_v=0 set is diagonal line")
    check(D_v_int((1, 1, 1)) == 0, "rank3 D_v(1,1,1)=0")
    check(D_v_int((1, 1, 1, 1)) == -2, "rank4 D_v(1,1,1,1)=-2")
    print(f"    rank3 nonzero D_v=0 vectors: {zeros_r3}; D_v(1,1,1,1)=-2 (indefinite rank>=4)")
    # W_{e_i}=W_{e_i+e_j}=1 / D_v=1 prefactor check
    for rank in (1, 2, 3):
        # W_{e1}: D=1 => gamma exponent 0; T_1=0 all; prefactors all 0
        v_affs = [aff_var(rank, 0, coef=0, const=(1 if j == 0 else 0)) for j in range(rank)]
        exps = W_exponents(v_affs, 1, rank)
        allzero = all(p_is_zero(e) for e in exps)
        check(allzero, f"W_e1 prefactor exponents not zero rank={rank}")
        if rank >= 2:
            v_affs = [aff_var(rank, 0, coef=0, const=(1 if j in (0, 1) else 0)) for j in range(rank)]
            exps = W_exponents(v_affs, 1, rank)
            check(all(p_is_zero(e) for e in exps), f"W_e1+e2 prefactor exponents not zero rank={rank}")
    print("    W_{e1}, W_{e1+e2} have all Tate prefactor exponents 0 (D_v=1 support)")

    # (1f) Tatenet prefactor formulas vs direct P_D for quotient
    print("1f. Quotient C_{b,v} exponents: gamma=(b^2-1)D_v, U_j=T_{b v_j}-T_{v_j}")
    for b in (3, 5):
        for v in [(1,), (2,), (1, 2), (1, 2, 3)]:
            rank = len(v)
            v_affs = [aff_var(rank, 0, coef=0, const=v[j]) for j in range(rank)]
            exps = C_exponents(v_affs, b, rank)
            z0 = tuple([0] * rank)
            D = D_v_int(v)
            check(p_eval(exps[0], z0) == (b * b - 1) * D, "C gamma exponent")
            for j in range(rank):
                Tv = v[j] * (v[j] - 1) // 2
                Tbv = (b * v[j]) * (b * v[j] - 1) // 2
                check(p_eval(exps[j + 1], z0) == Tbv - Tv, "C U exponent")
    print("    quotient prefactor exponent formulas verified")


# ---------------------------------------------------------------------------
# SECTION 2: Actual families and optimization
# ---------------------------------------------------------------------------

RECORDS = []


def evaluate_family(name, s, domain, bases_polys, qpoly, rank_note="", print_detail=False,
                    degU=2, extra=None):
    """bases_polys: list of (base_name, poly). Optimize each base independently."""
    global FAMILIES_OPTIMIZED
    bd = compute_basis_data(s, domain, degU=degU)
    out = {'name': name, 's': s, 'domain_size': len(domain), 'bases': []}
    for base_name, poly in bases_polys:
        if p_is_zero(poly):
            out['bases'].append({
                'base': base_name, 'poly': poly, 'zero': True,
                'split0': {'W': 0, 'deg': 0, 'n_pairs': 0, 'bits': coeff_bit_metrics({})},
                'opt': None, 'whole': cost_whole(poly, domain, degU),
            })
            continue
        FAMILIES_OPTIMIZED += 1
        opt = optimize_lambda(poly, qpoly, s, bd, degU=degU)
        split0 = cost_split(poly, bd, s)
        whole = cost_whole(poly, domain, degU)
        best = opt['best']
        rec = {
            'base': base_name, 'poly': poly, 'zero': False, 'opt': opt,
            'split0': split0, 'whole': whole,
            'red_W': best['W'], 'red_deg': best['deg'],
            'red_coeffs': best['coeffs'],
            'red_n_pairs': len(best['active']),
            'B_C9_W': min(split0['W'], whole['W_shift']),
            'B_C9_deg': min(split0['deg'], whole['deg_shift']),
        }
        # positivity min exponent for active reduced pairs
        min_pos = min(bd[k]['min_pos'] for k in best['active']) if best['active'] else None
        rec['red_min_pos'] = min_pos
        if min_pos is not None:
            check(min_pos >= 1, f"{name}/{base_name}: reduced positivity")
        # value equality on domain for chosen lambda
        lam = best['lam']
        P2 = p_sub(poly, p_scale(qpoly, lam))
        check(all(p_eval(P2, z) == p_eval(poly, z) for z in domain),
              f"{name}/{base_name}: reduced exponent values equal on domain")
        rec['lam'] = lam
        out['bases'].append(rec)
        if print_detail:
            print(f"\n  [{name} / {base_name}]  ({rank_note})")
            print(f"    domain size={len(domain)}; coeffs: {fmt_coeffs(coeffs_from_poly(poly))}")
            print(f"    q coeffs: {fmt_coeffs(coeffs_from_poly(qpoly))}")
            print(f"    integer lambda candidates (breakpoints c_j/q_j): {opt['int_breaks']}")
            print(f"    all breakpoints: {opt['frac_breaks']}")
            for e in opt['evals']:
                print(f"      lam={e['lam']:+d}: W={e['W']}, deg={e['deg']}, "
                      f"pairs={len(e['coeffs'])}, max|c|={e['bits']['max_abs']}, "
                      f"sum_bits={e['bits']['sum_bits']}, pow_cost={e['bits']['pow_cost']}")
            print(f"    best lam={lam}; tied on (deg,W): {opt['tied_best']}; "
                  f"L1-coeff best lam={opt['l1_best_lam']} (weighted L1={opt['l1_best_val']})")
            print(f"    reduced coeffs: {fmt_coeffs(coeffs_from_poly(best['coeffs']))}")
            print(f"    W: split(lam=0)={split0['W']}, reduced={best['W']}, "
                  f"whole_pub={whole['W_pub']}, whole_shift={whole['W_shift']}; "
                  f"B_C9_opt=min(split0,whole_shift)={rec['B_C9_W']}")
            print(f"    degree W*K (K={degU}): split0={split0['deg']}, reduced={best['deg']}, "
                  f"B_C9_opt={rec['B_C9_deg']}")
            print(f"    N'=1+K*W (E_*=0): split0={1 + split0['deg']}, "
                  f"reduced={1 + best['deg']}, B_C9_opt={1 + rec['B_C9_deg']}")
            print(f"    bit metrics: orig max_abs={split0['bits']['max_abs']} "
                  f"max_bits={split0['bits']['max_bits']} sum_bits={split0['bits']['sum_bits']} "
                  f"pow_cost={split0['bits']['pow_cost']}; reduced max_abs={best['bits']['max_abs']} "
                  f"max_bits={best['bits']['max_bits']} sum_bits={best['bits']['sum_bits']} "
                  f"pow_cost={best['bits']['pow_cost']}; L1-opt pow_cost={opt['l1_at_best_l1']['bits']['pow_cost']}")
            print(f"    positivity min(B_j+s_j) over domain = {min_pos}")
    RECORDS.append(out)
    return out


def test_families():
    section("SECTION 2: actual exponent matrices/families, breakpoint lambda search, C9-1 comparison")
    K = 2

    # ---- Rank 1, Example 3.3 chain, k=1,J=4, C=10, i=C+x
    print("\n2a. Rank-1 Example 3.3 chain (E/F13, ord=9, endpoints 0,1,4,9; b=1,3,5)")
    s = 1
    a = [0]
    dom_r1 = make_sphere_domain(1, 4, a, [])
    print(f"    domain: sphere x^2=4 in z=x, k=1,J=4, points={dom_r1}")
    affs_v = [aff_var(1, 0, coef=1, const=10)]  # v(x)=i e_1, i=10+x
    q_r1 = q_identity_poly(1, 1, 4, [0])
    names_r1 = ["T0", "T1", "T2"]
    polys_gamma = []
    polys_u1 = []
    term_info = chain_term_exponents(affs_v, 1, [0, 1, 4, 9], e_index=0)
    for (j, names, exps) in term_info:
        polys_gamma.append(exps[0])
        polys_u1.append(exps[1])
    print(matrix_rows_string(["T%d gamma" % j for j in range(3)], polys_gamma, s))
    print(matrix_rows_string(["T%d U1" % j for j in range(3)], polys_u1, s))
    evaluate_family("R1-Ex33-gamma", s, dom_r1,
                    [("T%d" % j, polys_gamma[j]) for j in range(3)], q_r1,
                    rank_note="rank1 Example3.3 chain, k=1,J=4,C=10", print_detail=True, degU=K)
    evaluate_family("R1-Ex33-U1", s, dom_r1,
                    [("T%d" % j, polys_u1[j]) for j in range(3)], q_r1,
                    rank_note="rank1 Example3.3 chain, k=1,J=4,C=10", print_detail=True, degU=K)

    # rank1 k=2 log digits i=C+x1+B x2, J=5 sphere
    dom_r1b = make_sphere_domain(2, 5, [0, 0], [])
    v_r1b = [aff_add(aff_const(2, 10), aff_var(2, 0, 1, 0), aff_var(2, 1, 5, 0))]
    q_2 = q_identity_poly(2, 2, 5, [0, 0])
    ti = chain_term_exponents(v_r1b, 1, [0, 1, 4, 9], e_index=0)
    evaluate_family("R1-Ex33-2digit-gamma", 2, dom_r1b,
                    [("T%d" % j, exps[0]) for (j, nm, exps) in ti], q_2,
                    rank_note="rank1 Example3.3 chain, i=10+x1+5x2, k=2,J=5", print_detail=False, degU=K)
    evaluate_family("R1-Ex33-2digit-U1", 2, dom_r1b,
                    [("T%d" % j, exps[1]) for (j, nm, exps) in ti], q_2,
                    rank_note="rank1 Example3.3 chain, i=10+x1+5x2, k=2,J=5", print_detail=False, degU=K)

    # ---- Rank 2 log search v=(i,-1), i=10+x1+5x2, k=2,J=5
    print("\n2b. Rank-2 log-search net v(x)=(i,-1), i=10+x1+5x2, sphere k=2,J=5")
    s2 = 2
    i_aff = aff_add(aff_const(2, 10), aff_var(2, 0, 1, 0), aff_var(2, 1, 5, 0))
    v_r2 = [i_aff, aff_const(2, -1)]
    ti2 = chain_term_exponents(v_r2, 2, [0, 1, 4, 9], e_index=0)
    # print one matrix for T1 bases
    t1_names = ["gammaLambda", "U1", "U2"]
    t1_polys = ti2[1][2]
    print(matrix_rows_string(["T1 " + nm for nm in t1_names], t1_polys, s2))
    for bidx, bn in enumerate(t1_names):
        evaluate_family("R2-log-T1-" + bn, s2, dom_r1b,
                        [(bn, t1_polys[bidx])], q_2,
                        rank_note="rank2 logsearch v=(i,-1), k=2,J=5", print_detail=(bidx == 0), degU=K)
    evaluate_family("R2-log-all", s2, dom_r1b,
                    [(nm, exps[bidx]) for (j, nms, exps) in ti2 for bidx, nm in enumerate(nms)],
                    q_2, rank_note="rank2 logsearch all Tj bases", print_detail=False, degU=K)

    # ---- Pure small nets rank2 v=(z1,z2), rank3 v=(z1,z2,z3)
    print("\n2c. Pure small nets: rank2 v=(z1,z2) on sphere k=2,J=5; rank3 v=(z1,z2,z3) on k=3,J=6")
    v2 = [aff_var(2, 0), aff_var(2, 1)]
    # print exponent matrix for W_v and C_{3,v}
    exps_r2_W = W_exponents(v2, 1, 2)
    exps_r2_C3 = C_exponents(v2, 3, 2)
    exps_r2_C5 = C_exponents(v2, 5, 2)
    print(matrix_rows_string(["W gamma", "W U1", "W U2", "C3 gamma", "C3 U1", "C3 U2"],
                             [exps_r2_W[0], exps_r2_W[1], exps_r2_W[2],
                              exps_r2_C3[0], exps_r2_C3[1], exps_r2_C3[2]], 2))
    for nm, poly in [("W-gamma", exps_r2_W[0]), ("W-U1", exps_r2_W[1]),
                     ("C3-gamma", exps_r2_C3[0]), ("C5-gamma", exps_r2_C5[0])]:
        evaluate_family("R2-pure-" + nm, 2, dom_r1b, [(nm, poly)], q_2,
                        rank_note="rank2 pure v=(z1,z2), J=5",
                        print_detail=(nm in ("W-gamma", "C3-gamma")), degU=K)

    # rank3 pure
    s3 = 3
    a3 = [0, 0, 0]
    dom_r3 = make_sphere_domain(3, 6, a3, [])
    q_r3 = q_identity_poly(3, 3, 6, a3)
    v3 = [aff_var(3, 0), aff_var(3, 1), aff_var(3, 2)]
    exps_r3_W = W_exponents(v3, 1, 3)
    exps_r3_C3 = C_exponents(v3, 3, 3)
    print(matrix_rows_string(["W gamma", "W U1", "W U2", "W U3", "C3 gamma", "C3 U1"],
                             [exps_r3_W[0], exps_r3_W[1], exps_r3_W[2], exps_r3_W[3],
                              exps_r3_C3[0], exps_r3_C3[1]], 3))
    for nm, poly in [("W-gamma", exps_r3_W[0]), ("W-U1", exps_r3_W[1]), ("C3-gamma", exps_r3_C3[0]),
                     ("C3-U1", exps_r3_C3[1])]:
        evaluate_family("R3-pure-" + nm, 3, dom_r3, [(nm, poly)], q_r3,
                        rank_note="rank3 pure v=(z1,z2,z3), J=6",
                        print_detail=(nm in ("W-gamma", "C3-gamma")), degU=K)

    # ---- Coordinate shift test rank3: z=x+a, P_gamma=D_z-1
    print("\n2d. Coordinate-shift test: rank3 P_gamma = D_z(z)-1, z=x+a, sphere k=3,J=6")
    # Need duplicate families with separate names; evaluate_family computes basis data internally.
    for a_shift in ([0, 0, 0], [1, 0, 0], [1, -1, 0]):
        dom_s = make_sphere_domain(3, 6, a_shift, [])
        q_s = q_identity_poly(3, 3, 6, a_shift)
        evaluate_family(f"R3-shift-{a_shift}-Wgamma", 3, dom_s,
                        [("W-gamma", exps_r3_W[0])], q_s,
                        rank_note=f"rank3 v=z=x+a, a={a_shift}, J=6",
                        print_detail=True, degU=K)

    # ---- Sphere-embedded C9-1 family P=d1*d2+2x; thresholds J=1,4,9,16
    print("\n2e. Sphere-embedded C9-1 pair family P=d1*d2+2x, d1,d2 in 0..4, x^2=J")
    for Jm, m in [(1, 1), (4, 2), (9, 3), (16, 4)]:
        dom = make_sphere_domain(1, Jm, [0], [(0, 4), (0, 4)])
        # z=(x,d1,d2) index order: sphere x is var0, d1 var1, d2 var2
        d1 = aff_var(3, 1); d2 = aff_var(3, 2); xx = aff_var(3, 0)
        P_emb = p_add(aff_mul_quad(d1, d2), aff_to_poly(aff_scale(xx, 2)))
        q_emb = q_identity_poly(3, 1, Jm, [0])
        evaluate_family(f"R3-embedC91-J{Jm}", 3, dom, [("P=d1d2+2x", P_emb)], q_emb,
                        rank_note=f"C9-1-embedded, x=+/-{m}, J={Jm}",
                        print_detail=(Jm == 4), degU=K)

    # ---- C9-1 original families: no exact sphere identity -> lam=0 only control
    print("\n2f. Original C9-1 pair families without exact sphere constraint: no-reduction controls")
    # B3-1 P=d10*d11+z, domain d10,d11 in 0..4, z in -1..1
    dom_b31 = box_domain([(0, 4), (0, 4), (-1, 1)])
    d10 = aff_var(3, 0); d11 = aff_var(3, 1); zz = aff_var(3, 2)
    P_b31 = p_add(aff_mul_quad(d10, d11), aff_to_poly(zz))
    # identity lattice is zero polynomial
    q_zero = {}
    evaluate_family("C91-B31-orig-P", 3, dom_b31, [("P=d10d11+z", P_b31)], q_zero,
                    rank_note="C9-1 B3-1 original, no exact sphere identity; lam=0 only",
                    print_detail=True, degU=K)
    # B3-2 P1=nu*k+l, P2=k^2-l on l[-1,1],nu[-2,2],k[-2,1]
    dom_b32 = box_domain([(-1, 1), (-2, 2), (-2, 1)])
    lv = aff_var(3, 0); nv = aff_var(3, 1); kv = aff_var(3, 2)
    P_b32_1 = p_add(aff_mul_quad(nv, kv), aff_to_poly(lv))
    P_b32_2 = p_sub(aff_mul_quad(kv, kv), aff_to_poly(lv))
    evaluate_family("C91-B32-orig-P1P2", 3, dom_b32,
                    [("P1=nu*k+l", P_b32_1), ("P2=k^2-l", P_b32_2)], {},
                    rank_note="C9-1 B3-2 original, no exact identity; lam=0 only",
                    print_detail=False, degU=K)

    # ---- Controls: no reduction possible / odd obstruction / worsens
    print("\n2g. Reduction controls: odd binom, cross term, linear, worsening lambda")
    # odd binom P=binom(x,2) on k=1,J=4
    dom_c1 = make_sphere_domain(1, 4, [0], [])
    P_odd = {('b', 0): 1}
    evaluate_family("ctrl-odd-binom", 1, dom_c1, [("C(x,2)", P_odd)], q_r1,
                    rank_note="k=1,J=4, P=binom(x,2) (odd coeff; q_binom=2)",
                    print_detail=True, degU=K)
    # cross only P=x1*x2 on k=2,J=5
    P_cross = {('c', 0, 1): 1}
    evaluate_family("ctrl-cross-only", 2, dom_r1b, [("x1*x2", P_cross)], q_2,
                    rank_note="k=2,J=5, P=x1*x2 (q has no cross)",
                    print_detail=True, degU=K)
    # linear only P=x1 on k=2,J=5
    P_lin = {('z', 0): 1}
    evaluate_family("ctrl-linear-only", 2, dom_r1b, [("x1", P_lin)], q_2,
                    rank_note="k=2,J=5, P=x1; any lam!=0 adds binom pairs",
                    print_detail=True, degU=K)

    # ---- Summary of all records
    print("\n2h. Summary across all optimized base-exponent families")
    n_beats_split = 0
    n_beats_C9 = 0
    n_ties_C9 = 0
    n_loses_C9 = 0
    n_lam_nonzero_optimal = 0
    n_bits_grew = 0
    for rec in RECORDS:
        for b in rec['bases']:
            if b.get('zero', False):
                continue
            if b['red_W'] < b['split0']['W']:
                n_beats_split += 1
            if b['red_W'] < b['B_C9_W']:
                n_beats_C9 += 1
            elif b['red_W'] == b['B_C9_W']:
                n_ties_C9 += 1
            else:
                n_loses_C9 += 1
            if b['opt']['best']['lam'] != 0:
                n_lam_nonzero_optimal += 1
            if b['opt']['best']['bits']['max_bits'] > b['split0']['bits']['max_bits']:
                n_bits_grew += 1
    print(f"    optimized base-exponent families: {FAMILIES_OPTIMIZED}")
    print(f"    reduced basis-split strictly beats lambda=0 basis-split: {n_beats_split}")
    print(f"    reduced basis-split strictly beats B_C9=min(split0,whole_shift): {n_beats_C9}")
    print(f"    ties B_C9: {n_ties_C9}; loses to B_C9: {n_loses_C9}")
    print(f"    nonzero optimal lambda: {n_lam_nonzero_optimal}; families with max coefficient bit growth: {n_bits_grew}")
    print(f"    total integer lambda candidates evaluated: {OPT_CANDIDATES_EVALUATED}; "
          f"optimization time so far: {OPT_TIME:.4f}s")
    # Compact table of every family/base result
    print("\n    Compact family table (K=2, E_*=0; N=1+2*W):")
    hdr = ("%-30s %-11s %5s %6s %6s %6s %6s %6s %6s %5s %5s %s" %
           ("family", "base", "lam*", "W_split", "W_red", "W_Bc9", "N_split", "N_red",
            "N_Bc9", "p0", "p1", "bits_max(orig->red)"))
    print("    " + hdr)
    for rec in RECORDS:
        for b in rec['bases']:
            if b.get('zero', False):
                print("    %-30s %-11s zero exponent (omitted)" % (rec['name'], b['base']))
                continue
            print("    %-30s %-11s %5d %6d %6d %6d %6d %6d %6d %5d %5d %d->%d" % (
                rec['name'], b['base'], b['lam'], b['split0']['W'], b['red_W'],
                b['B_C9_W'], 1 + b['split0']['deg'], 1 + b['red_deg'],
                1 + b['B_C9_deg'], b['split0']['n_pairs'], b['red_n_pairs'],
                b['split0']['bits']['max_bits'], b['opt']['best']['bits']['max_bits']))
    return {'n_beats_split': n_beats_split, 'n_beats_C9': n_beats_C9,
            'n_ties_C9': n_ties_C9, 'n_loses_C9': n_loses_C9}


# ---------------------------------------------------------------------------
# SECTION 3: Exhaustive small coefficient grid on sphere k=2,J=5
# ---------------------------------------------------------------------------

def test_grid():
    section("SECTION 3: exhaustive small-coefficient grid on exact sphere k=2,J=5")
    global OPT_CANDIDATES_EVALUATED, OPT_TIME
    t0 = time.time()
    k, s, J = 2, 2, 5
    dom = sphere_points(k, J)  # z=x unshifted; s=2
    bd = compute_basis_data(s, dom, degU=2)
    keys = basis_keys(s)
    w = {key: bd[key]['w'] for key in keys}
    # basis values at sphere points for whole-pair range
    point_basis = []
    for z in dom:
        point_basis.append({key: basis_eval_key(key, z) for key in keys})
    q = q_identity_poly(s, k, J, [0, 0])
    qv = {key: q.get(key, 0) for key in keys}
    print(f"    domain points={len(dom)}; basis weights w=u+s: "
          + ", ".join(f"{key}:{w[key]}" for key in keys))
    print(f"    identity q={fmt_coeffs(coeffs_from_poly(q))}")
    counts = {
        'total': 0, 'zero_poly': 0, 'red_beats_split': 0, 'red_beats_C9': 0,
        'red_ties_C9': 0, 'red_loses_C9': 0, 'lam_nonzero_best': 0,
        'lam_nonzero_beats_C9': 0, 'unique_best_zero': 0, 'ties_key_lambda': 0,
        'bits_grew_best': 0, 'no_integral_breakpoint_except_0': 0,
    }
    cand_total = 0
    # c0 in [-2,2], a1,a2 in [-2,2], b1,b2 in [-2,2], e in [-1,1]
    for c0 in range(-2, 3):
        for a1 in range(-2, 3):
            for a2 in range(-2, 3):
                for b1 in range(-2, 3):
                    for b2 in range(-2, 3):
                        for e in (-1, 0, 1):
                            counts['total'] += 1
                            coeffs = {}
                            if c0: coeffs[('1',)] = c0
                            if a1: coeffs[('z', 0)] = a1
                            if a2: coeffs[('z', 1)] = a2
                            if b1: coeffs[('b', 0)] = b1
                            if b2: coeffs[('b', 1)] = b2
                            if e: coeffs[('c', 0, 1)] = e
                            if not coeffs:
                                counts['zero_poly'] += 1
                                continue
                            # integer candidate lambdas from zeroing a coefficient
                            cand = {0}
                            for key, ci in coeffs.items():
                                qi = qv[key]
                                if qi != 0 and ci % qi == 0:
                                    cand.add(ci // qi)
                            if len(cand) == 1:
                                counts['no_integral_breakpoint_except_0'] += 1
                            cand_total += len(cand)
                            # split cost lambda=0
                            split0 = sum(w[key] for key in coeffs)
                            # optimize split cost over cand; tie: prefer 0 then smaller bits
                            best = None
                            best_lam_set = []
                            for lam in sorted(cand):
                                c2 = {}
                                for key in keys:
                                    val = coeffs.get(key, 0) - lam * qv[key]
                                    if val:
                                        c2[key] = val
                                cost = sum(w[key] for key in c2)
                                bitsum = sum(abs(v).bit_length() for v in c2.values())
                                score = (cost, bitsum, abs(lam), lam)
                                if best is None or score < best[0]:
                                    best = (score, lam, c2, cost)
                            best_score = best[0]; best_lam = best[1]; best_c2 = best[2]; best_cost = best[3]
                            # all optimal lambdas on (cost,) ignoring bit tiebreak
                            opt_lams = []
                            for lam in sorted(cand):
                                c2 = {key: coeffs.get(key, 0) - lam * qv[key] for key in keys}
                                c2 = {k2: v2 for k2, v2 in c2.items() if v2}
                                if sum(w[key] for key in c2) == best_cost:
                                    opt_lams.append(lam)
                            if len(opt_lams) > 1:
                                counts['ties_key_lambda'] += 1
                            if opt_lams == [0]:
                                counts['unique_best_zero'] += 1
                            if best_lam != 0:
                                counts['lam_nonzero_best'] += 1
                            if best_cost < split0:
                                counts['red_beats_split'] += 1
                            # whole-pair ranges over sphere points
                            vals = [sum(coeffs.get(key, 0) * point_basis[i][key] for key in coeffs)
                                    for i in range(len(dom))]
                            l, u = min(vals), max(vals)
                            W_whole = u - l + 1
                            B_C9 = min(split0, W_whole)
                            if best_cost < B_C9:
                                counts['red_beats_C9'] += 1
                            elif best_cost == B_C9:
                                counts['red_ties_C9'] += 1
                            else:
                                counts['red_loses_C9'] += 1
                            if best_lam != 0 and best_cost < B_C9:
                                counts['lam_nonzero_beats_C9'] += 1
                            orig_maxbits = max(abs(v).bit_length() for v in coeffs.values())
                            red_maxbits = max(abs(v).bit_length() for v in best_c2.values()) if best_c2 else 0
                            if red_maxbits > orig_maxbits:
                                counts['bits_grew_best'] += 1
    dt = time.time() - t0
    OPT_TIME += dt
    OPT_CANDIDATES_EVALUATED += cand_total
    for kk in ['total', 'zero_poly', 'red_beats_split', 'red_beats_C9', 'red_ties_C9',
               'red_loses_C9', 'lam_nonzero_best', 'lam_nonzero_beats_C9',
               'unique_best_zero', 'ties_key_lambda', 'bits_grew_best',
               'no_integral_breakpoint_except_0']:
        print(f"    {kk}: {counts[kk]}")
    print(f"    candidate lambda evaluations: {cand_total}; grid time: {dt:.3f}s")
    check(counts['total'] == 5 * 5 ** 4 * 3, "grid size")
    check(counts['red_beats_C9'] + counts['red_ties_C9'] + counts['red_loses_C9']
          == counts['total'] - counts['zero_poly'], "grid partition")
    check(counts['lam_nonzero_best'] > 0, "grid has nontrivial reductions")
    return counts


# ---------------------------------------------------------------------------
# SECTION 4: exact interpolation / coefficient tests
# ---------------------------------------------------------------------------

def unit_pow_series(R, V, c, K):
    if c == 0:
        res = [R.zero] * (K + 1)
        res[0] = R.one
        return res
    return c9.s_pow_unit(R, V, c, K)


def eval_series_at_node(R, series, lam):
    return c9.eval_poly_power_basis(R, series, lam)


def build_pairs(R, K, V, coeffs, bd, s):
    """Canonical basis-split shifted pairs for base series V and exponent
    coefficients coeffs (dict basis_key -> integer coefficient)."""
    pairs = []
    for key in basis_keys(s):
        c = coeffs.get(key, 0)
        if c == 0:
            continue
        dat = bd[key]
        pairs.append({
            'key': key, 'coeff': c,
            'series': unit_pow_series(R, V, c, K),
            'shift': dat['s'], 'w': dat['w'], 'u': dat['u'],
            'l': dat['l'], 'min_pos': dat['min_pos'],
        })
    return pairs


def group_domain_for_pairs(pairs_by_base, weights_by_point, s):
    """Aggregate domain weights by the tuple of exponents B_key(z)+s_j
    across all active pairs of all bases."""
    flat_pairs = []
    for bi, pairs in enumerate(pairs_by_base):
        for pi, pr in enumerate(pairs):
            flat_pairs.append(pr)
    groups = {}
    for (z, w) in weights_by_point:
        if w == 0:
            continue
        sig = []
        for pr in flat_pairs:
            e = basis_eval_key(pr['key'], z) + pr['shift']
            if e < 1:
                raise ValueError("nonpositive shifted exponent in node evaluation")
            sig.append(e)
        sig = tuple(sig)
        groups[sig] = groups.get(sig, 0) + w
    # drop exact multiples of modulus later? keep nonzero integer; R.smul mods
    return groups, flat_pairs


def eval_node_sum(R, K, pairs_by_base, groups, nodes, flat_pairs):
    vals = []
    for lam in nodes:
        basevals = []
        for pr in flat_pairs:
            basevals.append(eval_series_at_node(R, pr['series'], lam))
        pow_cache = {}
        acc = R.zero
        for sig, w in groups.items():
            term = R.one
            for idx, (pr, exp) in enumerate(zip(flat_pairs, sig)):
                keyc = (idx, exp)
                if keyc not in pow_cache:
                    pow_cache[keyc] = R.pow(basevals[idx], exp)
                term = R.mul(term, pow_cache[keyc])
            acc = R.add(acc, R.smul(w % R.M, term))
        vals.append(acc)
    return vals


def interp_side(R, K, bases_specs, weights_by_point, s, bd, return_stats=False):
    """bases_specs: list of (V_series, coeffs_dict, base_name).
    weights_by_point: list of (z, scalar_weight_int), already cleared.
    Returns low coefficients after interpolation and common-shift undo
    (C9-1: shifts s_j=max(0,1-l_j) applied in interpoland, undone after)."""
    global INTERP_TIME
    t0 = time.time()
    pairs_by_base = []
    for (V, coeffs, name) in bases_specs:
        if not R.is_unit(V[0]):
            raise ValueError("base series constant term is not a unit")
        pairs_by_base.append(build_pairs(R, K, V, coeffs, bd, s))
    groups, flat_pairs = group_domain_for_pairs(pairs_by_base, weights_by_point, s)
    Wsum = sum(pr['w'] for pr in flat_pairs)
    deg_bound = K * Wsum
    N = 1 + deg_bound
    if N > R.p ** R.m - 1:
        raise ValueError("need %d nodes but residue field has only %d nonzero" %
                         (N, R.p ** R.m - 1))
    nodes = c9.nodes_for(R, N)
    vals = eval_node_sum(R, K, pairs_by_base, groups, nodes, flat_pairs)
    interp = c9.interpolate(R, nodes, vals)
    low = c9.s_truncate_poly(R, interp, K)
    # common shift U_sh = prod W_j^{s_j}, undo via series inverse
    Ush = [R.one] + [R.zero] * K
    id_series = [R.one] + [R.zero] * K
    for pr in flat_pairs:
        if pr['shift'] != 0:
            fac = c9.s_pow_unit(R, pr['series'], pr['shift'], K)
            Ush = c9.s_mul(R, Ush, fac, K)
    if Ush == id_series:
        undone = low
    else:
        Uinv = c9.s_inv(R, Ush, K)
        undone = c9.s_mul(R, low, Uinv, K)
    dt = time.time() - t0
    INTERP_TIME += dt
    out = {'undone': undone, 'low': low, 'N': N, 'W': Wsum,
           'n_nodes': len(nodes), 'n_groups': len(groups),
           'n_pairs': len(flat_pairs), 'pairs': flat_pairs,
           'nodes': nodes, 'time': dt}
    if return_stats:
        return out
    return out


def interp_whole_pair(R, K, V, poly, domain_weights, s):
    """C9-1 whole-pair interpolation with signed shift s_sh=1-l,
    codegree bound K*(u-l+1), positivity exponent P+s_sh in [1,W+1]."""
    global INTERP_TIME
    t0 = time.time()
    vals_p = [p_eval(poly, z) for (z, w) in domain_weights]
    l, u = min(vals_p), max(vals_p)
    s_sh = 1 - l
    W = u - l + 1
    N = 1 + K * W
    if N > R.p ** R.m - 1:
        raise ValueError("whole pair needs %d nodes > residue nonzero count" % N)
    nodes = c9.nodes_for(R, N)
    # aggregate by exponent P(z)+s_sh
    groups = {}
    for (z, w) in domain_weights:
        e = p_eval(poly, z) + s_sh
        if e < 1:
            raise ValueError("whole-pair exponent not positive")
        groups[e] = groups.get(e, 0) + w
    node_vals = []
    for lam in nodes:
        Vlam = eval_series_at_node(R, V, lam)
        acc = R.zero
        for e, w in groups.items():
            acc = R.add(acc, R.smul(w % R.M, R.pow(Vlam, e)))
        node_vals.append(acc)
    interp = c9.interpolate(R, nodes, node_vals)
    low = c9.s_truncate_poly(R, interp, K)
    # undo U_sh=V^{s_sh}
    if s_sh == 0:
        undone = low
    else:
        undo_fac = unit_pow_series(R, V, -s_sh, K)
        undone = c9.s_mul(R, low, undo_fac, K)
    dt = time.time() - t0
    INTERP_TIME += dt
    return {'undone': undone, 'N': N, 'W': W, 's_sh': s_sh, 'l': l, 'u': u,
            'nodes': nodes, 'time': dt}


def direct_series_sum(R, K, bases_series, exp_polys, weights_by_point, s):
    """Exact signed reference sum over domain: sum_z w(z) prod_b V_b(t)^{P_b(z)}."""
    groups = {}
    names = list(exp_polys.keys())
    for (z, w) in weights_by_point:
        if w == 0:
            continue
        sig = tuple(p_eval(exp_polys[nm], z) for nm in names)
        groups[sig] = groups.get(sig, 0) + w
    acc = [R.zero] * (K + 1)
    cache = {}
    for sig, w in groups.items():
        term = [R.one] + [R.zero] * K
        for nm, e in zip(names, sig):
            keyc = (nm, e)
            if keyc not in cache:
                cache[keyc] = c9.s_pow_unit(R, bases_series[nm], e, K)
            term = c9.s_mul(R, term, cache[keyc], K)
        acc = c9.s_add(R, acc, c9.s_smul(R, w, term))
    return acc


def recover_mod_p(R, coeffs, D_w):
    """Late division by p^e and multiply by (D' mod p)^-1 (D_w=p^e D')."""
    p, e = R.p, R.e
    pe = p ** e
    if D_w % pe != 0 or (D_w // pe) % p == 0:
        raise ValueError("D_w does not have p-adic form p^e D' with p not dividing D'")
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


def count_low_mismatch(R, low1, low2):
    return sum(1 for a, b in zip(low1, low2) if not R.eq(a, b))


def interp_weights_from_direct(domain, weights_direct, factor):
    out = []
    wd = dict(weights_direct)
    for z in domain:
        out.append((z, factor * wd.get(z, 0)))
    return out


def test_interpolation():
    global LOW_COEFF_CHECKS
    section("SECTION 4: exact interpolation coefficient tests, late division, negative controls")
    summary = {'reduced_cases': 0, 'baseline_cases': 0, 'offsphere_mismatches': 0,
               'offsupport_mismatches': 0, 'recovered_modp': 0, 'Dprime_ne1': 0}

    # ================= IZ1: Z/289, k=1, J=4, P=x^2-1 -> constant 3 =========
    print("\nIZ1. Z/289, K=2, sphere x^2=4 (x=+-2), P=x^2-1, q=x^2-4, lambda=1")
    R = c9.Ring(17, 1, 1, [0])
    K = 2
    U = [R.one, R.from_int(2), R.from_int(5)]
    dom = [(-2,), (2,)]
    s = 1
    bd = compute_basis_data(s, dom, degU=K)
    z1a = aff_var(1, 0)
    P = p_sub(aff_mul_quad(z1a, z1a), p_const(1))
    q = q_identity_poly(s, 1, 4, [0])
    opt = optimize_lambda(P, q, s, bd, degU=K)
    best = opt['best']
    check(best['lam'] == 1, "IZ1 optimal lambda should be 1")
    check(best['coeffs'] == {('1',): 3}, "IZ1 reduced coeffs should be constant 3")
    print(f"    P coeffs={fmt_coeffs(coeffs_from_poly(P))}; q={fmt_coeffs(coeffs_from_poly(q))}")
    print(f"    lambda candidates={opt['int_breaks']}; best lam={best['lam']}, reduced W={best['W']}, N'={1+best['deg']}")
    weights_direct = {(-2,): 1, (2,): 5}  # w(x)=x+3
    domains_weights_dir = [(z, weights_direct[z]) for z in dom]
    S_ref = direct_series_sum(R, K, {'U': U}, {'U': P}, domains_weights_dir, s)
    D_w = 34  # p^e * D', p=17, e=1, D'=2
    constructed = [(z, D_w * weights_direct[z]) for z in dom]
    res = interp_side(R, K, [(U, best['coeffs'], 'U')], constructed, s, bd, return_stats=True)
    exp_low = [R.smul(D_w, c) for c in S_ref]
    mm = count_low_mismatch(R, res['undone'], exp_low)
    check(mm == 0, f"IZ1 reduced low coefficients mismatch {mm}")
    LOW_COEFF_CHECKS += K + 1
    summary['reduced_cases'] += 1
    print(f"    reduced basis-split N'={res['N']} (nodes={res['n_nodes']}, groups={res['n_groups']}); "
          f"low coeff equal 34*S_ref: {mm == 0}")
    rec, div_ok = recover_mod_p(R, res['undone'], D_w)
    Smod = [R.reduce_mod_p(c) for c in S_ref]
    check(div_ok, "IZ1 divisibility by p^e")
    check(all(rec[i] == Smod[i] for i in range(K + 1)), "IZ1 recovered mod 17 mismatch")
    LOW_COEFF_CHECKS += K + 1
    summary['recovered_modp'] += 1
    summary['Dprime_ne1'] += 1
    print(f"    D_w=34=17*2 (D'=2): divisible by 17={div_ok}; multiply by (2^-1 mod 17)=9 recovers S_ref mod 17")
    # lambda=0 basis-split baseline node count
    split0 = cost_split(coeffs_from_poly(P), bd, s)
    N0 = 1 + split0['deg']
    check(N0 == 19 and N0 > 16, "IZ1 lambda=0 basis-split should require 19>16 nodes")
    print(f"    lambda=0 basis-split: W={split0['W']}, N={N0} > 16 nonzero residues (infeasible on Z/289)")
    # C9-1 whole-pair signed-shift baseline: constant P=3 => W=1, N=3
    whole = interp_whole_pair(R, K, U, P, constructed, s)
    mm_w = count_low_mismatch(R, whole['undone'], exp_low)
    check(mm_w == 0 and whole['N'] == 3, "IZ1 whole-pair baseline interpolation")
    LOW_COEFF_CHECKS += K + 1
    summary['baseline_cases'] += 1
    print(f"    C9-1 whole-pair signed-shift baseline: l=u={whole['l']}, s_sh={whole['s_sh']}, "
          f"N={whole['N']}; low coeff match={mm_w == 0}")

    # Off-sphere negative control: J'=9 (x=+-3) using reduced constant 3
    dom_off = [(-3,), (3,)]
    woff = [(z, 1) for z in dom_off]
    S_true_off = direct_series_sum(R, K, {'U': U},
                                   {'U': p_sub(aff_mul_quad(z1a, z1a), p_const(1))}, woff, s)
    S_red_off = direct_series_sum(R, K, {'U': U}, {'U': p_const(3)}, woff, s)
    mm_off = count_low_mismatch(R, S_true_off, S_red_off)
    check(mm_off > 0, "IZ1 off-sphere control did not fail")
    summary['offsphere_mismatches'] += mm_off
    print(f"    off-sphere control J'=9: reduced constant-3 differs in {mm_off}/{K+1} low coefficients "
          f"(true P=8 at x=+-3)")

    # ================= IZ2: Z/289, k=2, J=5, nonconstant reduced ============
    print("\nIZ2. Z/289, K=2, sphere x1^2+x2^2=5, P=x1^2+x2^2+2x1, lambda=1 -> 2x1+5")
    dom2 = sphere_points(2, 5)  # z=(x1,x2), 8 points
    s2 = 2
    bd2 = compute_basis_data(s2, dom2, degU=K)
    z1 = aff_var(2, 0); z2 = aff_var(2, 1)
    P2 = p_add(p_add(aff_mul_quad(z1, z1), aff_mul_quad(z2, z2)),
               aff_to_poly(aff_scale(z1, 2)))
    print(f"    domain points={dom2}")
    print(f"    P coeffs={fmt_coeffs(coeffs_from_poly(P2))}")
    check(coeffs_from_poly(P2) == {('z', 0): 3, ('z', 1): 1, ('b', 0): 2, ('b', 1): 2},
          "IZ2 P coefficients")
    q2 = q_identity_poly(s2, 2, 5, [0, 0])
    opt2 = optimize_lambda(P2, q2, s2, bd2, degU=K)
    best2 = opt2['best']
    check(best2['lam'] == 1, "IZ2 optimal lambda should be 1")
    check(best2['coeffs'] == {('z', 0): 2, ('1',): 5}, "IZ2 reduced coeffs")
    res2 = None
    D_w2 = 34
    wdirect2 = [(z, 1) for z in dom2]
    S_ref2 = direct_series_sum(R, K, {'U': U}, {'U': P2}, wdirect2, s2)
    wcon2 = [(z, D_w2) for z in dom2]
    res2 = interp_side(R, K, [(U, best2['coeffs'], 'U')], wcon2, s2, bd2, return_stats=True)
    exp_low2 = [R.smul(D_w2, c) for c in S_ref2]
    mm2 = count_low_mismatch(R, res2['undone'], exp_low2)
    check(mm2 == 0, f"IZ2 reduced low coefficients mismatch {mm2}")
    LOW_COEFF_CHECKS += K + 1
    summary['reduced_cases'] += 1
    rec2, div2 = recover_mod_p(R, res2['undone'], D_w2)
    Smod2 = [R.reduce_mod_p(c) for c in S_ref2]
    check(div2 and all(rec2[i] == Smod2[i] for i in range(K + 1)),
          "IZ2 late division recovery mod 17 failed")
    LOW_COEFF_CHECKS += K + 1
    summary['recovered_modp'] += 1
    summary['Dprime_ne1'] += 1
    split0_2 = cost_split(coeffs_from_poly(P2), bd2, s2)
    whole2 = cost_whole(P2, dom2, degU=K)
    N_split0 = 1 + split0_2['deg']
    N_whole2 = 1 + whole2['deg_shift']
    print(f"    lambda candidates={opt2['int_breaks']}; best lam={best2['lam']}; "
          f"reduced W={best2['W']}, N'={res2['N']} (groups={res2['n_groups']}, nodes={res2['n_nodes']})")
    print(f"    baseline split lam=0: W={split0_2['W']}, N={N_split0}; "
          f"whole-shift: l={whole2['l']},u={whole2['u']}, W={whole2['W_shift']}, N={N_whole2}")
    check(res2['N'] == 13 and N_split0 == 37 and N_whole2 == 19,
          "IZ2 node-count arithmetic 13 vs 37/19")
    check(res2['N'] <= 16 < N_whole2 < N_split0,
          "IZ2 reduced fits 16 nodes while both baselines do not")
    check(div2, "IZ2 divisibility by 17")
    print(f"    D_w=34 (D'=2) recovered mod 17: {all(rec2[i] == Smod2[i] for i in range(K + 1))}; "
          f"reduced N'=13<=16 < whole-shift 19 < split 37")
    print("    reduced pairs: " + "; ".join(
        f"key={k} coeff={c} W=[U^{c}] shift={bd2[k]['s']} (u={bd2[k]['u']}, w={bd2[k]['w']})"
        for k, c in [( ('z', 0), 2), (('1',), 5)]))
    Ush_exp = 2 * bd2[('z', 0)]['s']
    print(f"    common factor U_sh = ([U^2])^{bd2[('z',0)]['s']} = U^{Ush_exp}; one series inverse/undo per group")
    print(f"    denominator: D_w=34=p^e D' (p=17,e=1,D'=2); clearing weights unchanged; "
          f"recovery after undo divides by 17 and multiplies by 2^-1 mod 17")
    # Off-sphere control J'=10
    dom_off2 = sphere_points(2, 10)
    w_off2 = [(z, 1) for z in dom_off2]
    P2_red = p_add(p_to_linear_2x1 := aff_to_poly(aff_scale(z1, 2)), p_const(5))
    S_true_off2 = direct_series_sum(R, K, {'U': U}, {'U': P2}, w_off2, s2)
    S_red_off2 = direct_series_sum(R, K, {'U': U}, {'U': P2_red}, w_off2, s2)
    mm_off2 = count_low_mismatch(R, S_true_off2, S_red_off2)
    check(mm_off2 > 0, "IZ2 off-sphere control did not fail")
    summary['offsphere_mismatches'] += mm_off2
    # sample node difference count on off-sphere points
    lam_test = R.from_int(2)
    Ulam = eval_series_at_node(R, U, lam_test)
    changed_pts = 0
    for z in dom_off2:
        e_true = p_eval(P2, z); e_red = p_eval(P2_red, z)
        if not R.eq(R.pow(Ulam, e_true % (R.M)), R.pow(Ulam, e_red % (R.M))):
            changed_pts += 1
    print(f"    off-sphere control J'=10: {mm_off2}/{K+1} low coefficients differ; "
          f"{changed_pts}/{len(dom_off2)} pointwise node values differ at lambda=2")
    check(changed_pts > 0, "IZ2 off-sphere node values all equal")

    # ================= IZ3: GR(27,5), Example 6.2 weights, labels ===========
    print("\nIZ3. GR(27,5), K=2, Example 6.2 cleared weights (D_w=9 and 18), labels+sphere")
    R27, f27 = c9.make_ring(3, 2, 5)
    K = 2
    X_el = tuple([0, 1, 0, 0, 0])
    U0 = [R27.one, R27.one, R27.smul(3, X_el)]  # C9-1 B3-1 style unit series
    # domain: x in sphere J=4, labels (d10,d20,d11,d21) in 0..4^4
    dom3 = make_sphere_domain(1, 4, [0], [(0, 4), (0, 4), (0, 4), (0, 4)])
    s3 = 5
    bd3 = compute_basis_data(s3, dom3, degU=K)
    xv = aff_var(5, 0)
    d10v = aff_var(5, 1); d20v = aff_var(5, 2); d11v = aff_var(5, 3); d21v = aff_var(5, 4)
    P3 = p_sub(p_add(aff_mul_quad(d10v, d11v), aff_mul_quad(xv, xv)), p_const(1))
    q3 = q_identity_poly(s3, 1, 4, [0])
    opt3 = optimize_lambda(P3, q3, s3, bd3, degU=K)
    best3 = opt3['best']
    check(best3['lam'] == 1, "IZ3 optimal lambda should be 1")
    check(best3['coeffs'].get(('c', 1, 3), 0) == 1 and
          best3['coeffs'].get(('1',), 0) == 3 and len(best3['coeffs']) == 2,
          "IZ3 reduced coeffs should be d10*d11 + 3")
    print(f"    domain size={len(dom3)} (625 label pairs x 2 sphere points)")
    print(f"    P coeffs={fmt_coeffs(coeffs_from_poly(P3))}")
    print(f"    lambda candidates={opt3['int_breaks']}; best lam={best3['lam']}; "
          f"reduced coeffs={fmt_coeffs(coeffs_from_poly(best3['coeffs']))}")
    split0_3 = cost_split(coeffs_from_poly(P3), bd3, s3)
    whole3 = cost_whole(P3, dom3, degU=K)
    N_split3 = 1 + split0_3['deg']; N_whole3 = 1 + whole3['deg_shift']
    print(f"    W: split0={split0_3['W']}, reduced={best3['W']}, whole_shift={whole3['W_shift']}; "
          f"N: split0={N_split3}, reduced={1+best3['deg']}, whole_shift={N_whole3}")
    check((N_split3, 1 + best3['deg'], N_whole3) == (53, 37, 35),
          "IZ3 node-count arithmetic 53/37/35")
    direct_w3 = [(z, 1) for z in dom3]
    S_ref3 = direct_series_sum(R27, K, {'U': U0}, {'U': P3}, direct_w3, s3)
    for D_w3 in (9, 18):
        wcon3 = [(z, D_w3) for z in dom3]
        res3 = interp_side(R27, K, [(U0, best3['coeffs'], 'U')], wcon3, s3, bd3, return_stats=True)
        exp_low3 = [R27.smul(D_w3, c) for c in S_ref3]
        mm3 = count_low_mismatch(R27, res3['undone'], exp_low3)
        check(mm3 == 0, f"IZ3 D_w={D_w3}: reduced low coefficients mismatch {mm3}")
        LOW_COEFF_CHECKS += K + 1
        rec3, div3 = recover_mod_p(R27, res3['undone'], D_w3)
        Smod3 = [R27.reduce_mod_p(c) for c in S_ref3]
        check(div3 and all(rec3[i] == Smod3[i] for i in range(K + 1)),
              f"IZ3 D_w={D_w3}: late division recovery mod 3 failed")
        LOW_COEFF_CHECKS += K + 1
        summary['recovered_modp'] += 1
        if D_w3 == 18:
            summary['Dprime_ne1'] += 1
        print(f"    D_w={D_w3}" + (" =9*2 (D'=2)" if D_w3 == 18 else " (D'=1)") +
              f": N'={res3['N']} nodes={res3['n_nodes']} groups={res3['n_groups']}; "
              f"low= D_w*S_ref: {mm3 == 0}; divisible by 9: {div3}; recovered mod 3 matches: "
              f"{all(rec3[i] == Smod3[i] for i in range(K + 1))}")
        summary['reduced_cases'] += 1
    # whole-pair baseline interpolation for D_w=9 (N=35)
    wcon3 = [(z, 9) for z in dom3]
    wh3 = interp_whole_pair(R27, K, U0, P3, wcon3, s3)
    exp_low3 = [R27.smul(9, c) for c in S_ref3]
    mm_wh3 = count_low_mismatch(R27, wh3['undone'], exp_low3)
    check(mm_wh3 == 0 and wh3['N'] == 35, "IZ3 whole-pair baseline interpolation")
    LOW_COEFF_CHECKS += K + 1
    summary['baseline_cases'] += 1
    print(f"    C9-1 whole-pair signed-shift baseline: s_sh={wh3['s_sh']}, N={wh3['N']}; "
          f"low coeff match={mm_wh3 == 0}")

    # ================= IZ4: GR(27,5), signed difference, off-support ========
    print("\nIZ4. GR(27,5), K=2, signed difference H_A-H_B on nu in {-1,0,1}, sphere J=5")
    dom4 = make_sphere_domain(2, 5, [0, 0], [(-1, 1)])
    s4 = 3
    bd4 = compute_basis_data(s4, dom4, degU=K)
    x1 = aff_var(3, 0); x2 = aff_var(3, 1); nuv = aff_var(3, 2)
    # P_V = x1^2+x2^2+2x1 + nu*x1
    PV = p_add(p_add(aff_mul_quad(x1, x1), aff_mul_quad(x2, x2)),
               aff_to_poly(aff_scale(x1, 2)))
    PV = p_add(PV, aff_mul_quad(nuv, x1))
    # P_W = x1*x2 + nu^2
    PW = p_add(aff_mul_quad(x1, x2), aff_mul_quad(nuv, nuv))
    q4 = q_identity_poly(s4, 2, 5, [0, 0])
    optV = optimize_lambda(PV, q4, s4, bd4, degU=K)
    optW = optimize_lambda(PW, q4, s4, bd4, degU=K)
    bestV, bestW = optV['best'], optW['best']
    check(bestV['lam'] == 1, "IZ4 optimal lambda for P_V should be 1")
    check(bestW['lam'] == 0, "IZ4 optimal lambda for P_W should be 0")
    splitV0 = cost_split(coeffs_from_poly(PV), bd4, s4)
    splitW0 = cost_split(coeffs_from_poly(PW), bd4, s4)
    wholeV = cost_whole(PV, dom4, degU=K)
    wholeW = cost_whole(PW, dom4, degU=K)
    W_split0 = splitV0['W'] + splitW0['W']
    W_red = bestV['W'] + bestW['W']
    W_C9 = min(splitV0['W'], wholeV['W_shift']) + min(splitW0['W'], wholeW['W_shift'])
    print(f"    domain size={len(dom4)} (8 sphere points x 3 nu values)")
    print(f"    P_V coeffs={fmt_coeffs(coeffs_from_poly(PV))}")
    print(f"    P_V lambda candidates={optV['int_breaks']}; best lam={bestV['lam']}; "
          f"reduced={fmt_coeffs(coeffs_from_poly(bestV['coeffs']))}")
    print(f"    P_W coeffs={fmt_coeffs(coeffs_from_poly(PW))}")
    print(f"    P_W lambda candidates={optW['int_breaks']}; best lam={bestW['lam']}; "
          f"reduced={fmt_coeffs(coeffs_from_poly(bestW['coeffs']))}")
    print(f"    W totals: split0={W_split0}, reduced={W_red}, B_C9_opt={W_C9}; "
          f"N': split0={1+K*W_split0}, reduced={1+K*W_red}, B_C9={1+K*W_C9}")
    check((1 + K * W_split0, 1 + K * W_red) == (67, 43), "IZ4 node count arithmetic 67/43")
    # bases V=1+t, W=1-t+t^2 in R27[t]/t^3
    Vser = [R27.one, R27.one, R27.zero]
    Wser = [R27.one, R27.from_int(2), R27.from_int(1)]
    # direct weights H_A - H_B: +1 at nu=1, -1 at nu=-1, 0 at nu=0
    def nu_of(z): return z[2]
    direct_diff = []
    sideA_w = []
    sideB_w = []
    for z in dom4:
        n = nu_of(z)
        diffw = 1 if n == 1 else (-1 if n == -1 else 0)
        aw = 1 if n in (1, 0) else 0
        bw = 1 if n in (-1, 0) else 0
        direct_diff.append((z, diffw))
        sideA_w.append((z, aw))
        sideB_w.append((z, bw))
    exp_orig = {'V': PV, 'W': PW}
    bases_orig = {'V': Vser, 'W': Wser}
    S_ref4 = direct_series_sum(R27, K, bases_orig, exp_orig, direct_diff, s4)
    # reduced combined difference interpolation with D_w=9
    D_w4 = 9
    wcon4 = [(z, D_w4 * w) for (z, w) in direct_diff]
    res4 = interp_side(R27, K,
                       [(Vser, bestV['coeffs'], 'V'), (Wser, bestW['coeffs'], 'W')],
                       wcon4, s4, bd4, return_stats=True)
    exp_low4 = [R27.smul(D_w4, c) for c in S_ref4]
    mm4 = count_low_mismatch(R27, res4['undone'], exp_low4)
    check(mm4 == 0, f"IZ4 reduced signed-difference low mismatch {mm4}")
    LOW_COEFF_CHECKS += K + 1
    rec4, div4 = recover_mod_p(R27, res4['undone'], D_w4)
    Smod4 = [R27.reduce_mod_p(c) for c in S_ref4]
    check(div4 and all(rec4[i] == Smod4[i] for i in range(K + 1)),
          "IZ4 late division recovery mod 3 failed")
    LOW_COEFF_CHECKS += K + 1
    summary['reduced_cases'] += 1
    summary['recovered_modp'] += 1
    print(f"    reduced N'={res4['N']} (nodes={res4['n_nodes']}, groups={res4['n_groups']}); "
          f"low=9*S_ref: {mm4 == 0}; divisible by 9: {div4}; recovered mod3 matches: "
          f"{all(rec4[i] == Smod4[i] for i in range(K + 1))}")
    # Off-support pointwise equality and cancellation
    off_pts = [z for z in dom4 if nu_of(z) == 0]
    point_ok = True
    for z in off_pts:
        for nm, poly, redco in [('V', PV, bestV['coeffs']), ('W', PW, bestW['coeffs'])]:
            if p_eval(poly, z) != p_eval(redco, z):
                point_ok = False
    check(point_ok, "IZ4 reduced exponent values differ at off-support nu=0")
    # node-level cancellation of side A - side B on off-support points (same P')
    sample_nodes = res4['nodes'][:4]
    pairsV = build_pairs(R27, K, Vser, bestV['coeffs'], bd4, s4)
    pairsW = build_pairs(R27, K, Wser, bestW['coeffs'], bd4, s4)
    off_weights = [(z, 1) for z in off_pts]
    groups_off, flat_off = group_domain_for_pairs([pairsV, pairsW], off_weights, s4)
    off_vals = eval_node_sum(R27, K, [pairsV, pairsW], groups_off, sample_nodes, flat_off)
    # sideA and sideB both have weight 1 on off-support with the same P';
    # compute their off-support contributions explicitly and compare.
    sideA_off = [(z, 1) for z in off_pts]
    sideB_off = [(z, 1) for z in off_pts]
    gAo, fAo = group_domain_for_pairs([pairsV, pairsW], sideA_off, s4)
    gBo, fBo = group_domain_for_pairs([pairsV, pairsW], sideB_off, s4)
    vAo = eval_node_sum(R27, K, [pairsV, pairsW], gAo, sample_nodes, fAo)
    vBo = eval_node_sum(R27, K, [pairsV, pairsW], gBo, sample_nodes, fBo)
    check(all(R27.eq(a, b) for a, b in zip(vAo, vBo)),
          "IZ4 off-support side values not equal")
    print(f"    off-support points nu=0: {len(off_pts)}; reduced exponent values match original on all")

    # ---- Premature support-only control 1: asymmetric after expansion ------
    Qs = p_sub(aff_mul_quad(nuv, nuv), p_const(1))  # nu^2-1, vanishes at nu=+-1
    PWs = p_sub(PW, Qs)  # equals PW on support nu=+-1; differs at nu=0
    check(all(p_eval(PWs, z) == p_eval(PW, z) for z in dom4 if nu_of(z) != 0),
          "support-only PWs should equal PW on support")
    check(any(p_eval(PWs, z) != p_eval(PW, z) for z in dom4 if nu_of(z) == 0),
          "support-only PWs should differ off-support")
    # Side A uses reduced P_V and PWs; side B uses reduced P_V and PW.
    # Coeffs of PWs: expand directly (cross x1x2=1, const=1)
    coeffs_PWs = coeffs_from_poly(PWs)
    check(coeffs_PWs == {('c', 0, 1): 1, ('1',): 1}, "PWs coeffs x1x2+1")
    # weights side A direct H_A (nu=0,1), side B direct H_B (nu=-1,0), D_w=9
    wA_con = [(z, D_w4 * w) for (z, w) in sideA_w]
    wB_con = [(z, D_w4 * w) for (z, w) in sideB_w]
    resA_bad = interp_side(R27, K,
                           [(Vser, bestV['coeffs'], 'V'), (Wser, coeffs_PWs, 'W')],
                           wA_con, s4, bd4, return_stats=True)
    resB_bad = interp_side(R27, K,
                           [(Vser, bestV['coeffs'], 'V'), (Wser, bestW['coeffs'], 'W')],
                           wB_con, s4, bd4, return_stats=True)
    combined_bad = c9.s_sub(R27, resA_bad['undone'], resB_bad['undone'])
    mm_bad = count_low_mismatch(R27, combined_bad, exp_low4)
    check(mm_bad > 0, "asymmetric support-only control did not fail")
    summary['offsupport_mismatches'] += mm_bad
    print(f"    premature asymmetric support-only substitution (P_W -> P_W-(nu^2-1) on side A only): "
          f"{mm_bad}/{K+1} low coefficients wrong (off-support nu=0 cancellation broken)")
    # off-support node residual nonzero at sample nodes
    # evaluate sideA_off with PWs vs sideB_off with PW at one node via direct series at nodes
    lam0 = sample_nodes[0]
    pairsV_red = build_pairs(R27, K, Vser, bestV['coeffs'], bd4, s4)
    pairsW_red = build_pairs(R27, K, Wser, bestW['coeffs'], bd4, s4)
    pairsW_s = build_pairs(R27, K, Wser, coeffs_PWs, bd4, s4)
    # For off-support nu=0 both side weights 1; compare node values of new summands
    # (before undo is fine: same common factors? Not same; compare direct truncated
    # product values at node using original bases and exponent values evaluated at node.)
    Vlam = eval_series_at_node(R27, Vser, lam0)
    Wlam = eval_series_at_node(R27, Wser, lam0)
    # At a node, desired old factor values:
    z0 = off_pts[0]
    PV_red_val = p_eval(bestV['coeffs'], z0)
    PW_val = p_eval(PW, z0)
    PWs_val = p_eval(PWs, z0)
    # Compare the two sides' truncated series factors at this off-support point.
    U_V = unit_pow_series(R27, Vser, PV_red_val, K)
    U_W = unit_pow_series(R27, Wser, PW_val, K)
    U_Ws = unit_pow_series(R27, Wser, PWs_val, K)
    sideB_fac = c9.s_mul(R27, U_V, U_W, K)
    sideA_bad_fac = c9.s_mul(R27, U_V, U_Ws, K)
    check(any(not R27.eq(sideA_bad_fac[i], sideB_fac[i]) for i in range(K + 1)),
          "off-support side values should differ under support-only PWs")
    print(f"    at off-support example z={z0}: P_W(z)={PW_val}, PWs(z)={PWs_val} (differ); "
          f"truncated side-A and side-B factors differ, so off-support residual is nonzero")
    # Premature support-only control 2: positivity failure off-support
    # P=nu on nu in [-1,1]; support nu=+-1 has values +-1; Qs=nu^2-1 vanishes on support.
    Pnu = aff_to_poly(nuv)
    Pnu_s = p_add(Pnu, p_scale(Qs, 2))  # nu + 2(nu^2-1)
    check(all(p_eval(Pnu_s, z) == p_eval(Pnu, z) for z in dom4 if nu_of(z) != 0),
          "Pnu_s equals nu on support")
    # shift from support-only min l=-1 -> s=2; off-support value at nu=0 is -2 => exp 0
    val_off = min(p_eval(Pnu_s, z) + 2 for z in dom4 if nu_of(z) == 0)
    check(val_off == 0, "support-only positivity failure should give exponent 0")
    print(f"    support-only shift on P=nu gives P_s=nu+2(nu^2-1); at nu=0 value={p_eval(Pnu_s, (0,0,0))}, "
          f"with shift s=2 exponent={val_off} <=0 (strict positivity fails off-support)")
    # Global same support-only change on both sides preserves algebraic cancellation
    # if bounds/positivity hold; show off-support cancellation but note positivity risk.
    print("    (If the same support-only polynomial is used on both sides, off-support "
          "terms still cancel algebraically, but full-domain positivity/bounds must be checked.)")

    # Summary counts
    print(f"\n    interpolation cases reduced={summary['reduced_cases']}, baselines={summary['baseline_cases']}, "
          f"recovered mod p={summary['recovered_modp']}, D'!=1 cases={summary['Dprime_ne1']}")
    print(f"    low-coefficient equality checks counted: {LOW_COEFF_CHECKS}; "
          f"off-sphere mismatched coefficients={summary['offsphere_mismatches']}; "
          f"off-support mismatched coefficients={summary['offsupport_mismatches']}")
    return summary


# ---------------------------------------------------------------------------
# SECTION 5: ball aggregation interaction
# ---------------------------------------------------------------------------

def rational_rank(rows):
    """Exact rank over Q of a small matrix of integers."""
    if not rows:
        return 0
    M = [[Fraction(x) for x in row] for row in rows]
    nr, nc = len(M), len(M[0])
    rank = 0
    for col in range(nc):
        piv = None
        for r in range(rank, nr):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        pv = M[rank][col]
        for c in range(col, nc):
            M[rank][c] /= pv
        for r in range(nr):
            if r != rank and M[r][col] != 0:
                fac = M[r][col]
                for c in range(col, nc):
                    M[r][c] -= fac * M[rank][c]
        rank += 1
        if rank == nr:
            break
    return rank


def test_ball():
    section("SECTION 5: ball aggregation interaction (inequality ||x||^2 <= J)")
    # (5a) k=1,J=4 sphere vs ball, P=x^2-1, lambda=1 -> P'=3
    k, J, s = 1, 4, 1
    q = q_identity_poly(s, k, J, [0])
    P = p_sub(aff_mul_quad(aff_var(1, 0), aff_var(1, 0)), p_const(1))
    P_red = p_sub(P, q)  # lambda=1 -> 3
    sphere_pts = [(-2,), (2,)]
    ball_pts = [(-2,), (-1,), (0,), (1,), (2,)]
    check(all(p_eval(P_red, z) == p_eval(P, z) for z in sphere_pts),
          "sphere equality for P_red")
    interior = [z for z in ball_pts if sum(t * t for t in z) < J]
    changed = [z for z in interior if p_eval(P_red, z) != p_eval(P, z)]
    check(len(changed) == 3, "ball interior should have 3 changed points at J=4")
    print(f"5a. k=1,J=4: exact sphere points={sphere_pts} unchanged; "
          f"interior ball points changed={len(changed)}/{len(interior)}")
    for z in interior:
        print(f"    z={z}: ||x||^2={z[0]*z[0]}, Q={z[0]*z[0]-J}, "
              f"P={p_eval(P, z)} vs P'={p_eval(P_red, z)}")
    # truncated series ball sum difference at a concrete node/base
    R = c9.Ring(17, 1, 1, [0]); K = 2
    U = [R.one, R.from_int(2), R.from_int(5)]
    S_ball_true = direct_series_sum(R, K, {'U': U}, {'U': P}, [(z, 1) for z in ball_pts], 1)
    S_ball_red = direct_series_sum(R, K, {'U': U}, {'U': P_red}, [(z, 1) for z in ball_pts], 1)
    mm = count_low_mismatch(R, S_ball_true, S_ball_red)
    check(mm > 0, "ball sum should change under sphere reduction")
    print(f"    ball truncated sum differs in {mm}/{K+1} low coefficients over Z/289")
    # shell-wise variant: P reduced to J'-1 on each shell J'=0,1,4
    shells = {}
    for Jp in (0, 1, 4):
        pts = sphere_points(1, Jp)
        vals = set(p_eval(P, z) for z in pts)
        vals_red = set(Jp - 1 for z in pts)  # lambda=1, radius Jp
        check(vals == vals_red, f"shell J'={Jp} constant reduction")
        shells[Jp] = (pts, vals)
    print(f"    per-shell reductions: shells J'=0,1,4 give constants "
          f"{ {Jp: list(shells[Jp][1])[0] for Jp in shells} } (three different polynomials required)")
    # (5b) two ball representations of same scalar at norms 9,11 <= J=12
    reps = [(2, -2, 1), (-3, -1, 1)]
    norms = [sum(t * t for t in v) for v in reps]
    vals = [sum(5 ** j * v[j] for j in range(3)) for v in reps]
    check(norms == [9, 11] and vals[0] == vals[1] == 17, "ball two-representation toy")
    print(f"5b. B=5,k=3,J=12: two reps {reps} both represent scalar 17; norms={norms} (both < J=12)")
    check(all(n != 12 for n in norms), "contributing ball reps are interior, not on sphere J=12")
    # (5c) no nonzero quadratic identity vanishes on full ball J>=2
    for kk, JJ in [(2, 2), (3, 2)]:
        pts = [z for z in product(range(-isqrt(JJ) - 1, isqrt(JJ) + 2), repeat=kk)
               if sum(t * t for t in z) <= JJ]
        keys = basis_keys(kk)
        rows = [[basis_eval_key(key, z) for key in keys] for z in pts]
        rk = rational_rank(rows)
        check(rk == len(keys), f"ball JJ={JJ} k={kk} quadratic evaluation full rank")
        print(f"5c. k={kk},J={JJ}: ball points={len(pts)}, quadratic basis dim={len(keys)}, "
              f"evaluation rank={rk} => no nonzero quadratic identity on full ball")
    # J=1,k=2 exceptional cross identity x1*x2 vanishes on ball
    pts1 = [z for z in product(range(-2, 3), repeat=2) if sum(t * t for t in z) <= 1]
    keys = basis_keys(2)
    rows1 = [[basis_eval_key(key, z) for key in keys] for z in pts1]
    rk1 = rational_rank(rows1)
    check(rk1 == 5 and len(keys) == 6, "k=2,J=1 ball rank should be 5/6 (cross kernel)")
    check(all(z[0] * z[1] == 0 for z in pts1), "x1*x2 vanishes on k=2,J=1 ball")
    print(f"5d. exceptional k=2,J=1 ball: points={len(pts1)}, rank={rk1}/{len(keys)}; "
          f"only kernel direction is cross x1*x2 (also vanishes on sphere J=1)")
    return {'ball_low_mismatch': mm, 'ball_changed_interior': len(changed)}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    t0 = time.time()
    print("c10_quadratic_exponent_toy.py -- C10 Idea 15 exact feasibility study")
    print("All arithmetic exact; toy/computational checks only, not formal proof.")
    test_algebra()
    fam_stats = test_families()
    grid_stats = test_grid()
    interp_stats = test_interpolation()
    ball_stats = test_ball()
    dt = time.time() - t0
    section("SUMMARY")
    print(f"Assertions passed: {ASSERT_PASS}; failed: {ASSERT_FAIL}")
    print(f"Families optimized (base-exponent rows): {FAMILIES_OPTIMIZED}")
    print(f"Integer lambda candidates evaluated (families+grid): {OPT_CANDIDATES_EVALUATED}")
    print(f"Low-coefficient equalities checked: {LOW_COEFF_CHECKS}")
    print(f"Interpolation reduced cases: {interp_stats['reduced_cases']}; "
          f"baseline cases: {interp_stats['baseline_cases']}; "
          f"recovered mod p: {interp_stats['recovered_modp']}; "
          f"D'!=1 cases: {interp_stats['Dprime_ne1']}")
    print(f"Off-sphere mismatched low coefficients (controls): {interp_stats['offsphere_mismatches']}")
    print(f"Off-support mismatched low coefficients (controls): {interp_stats['offsupport_mismatches']}")
    print(f"Ball interior changed points: {ball_stats['ball_changed_interior']}; "
          f"ball low-coefficient mismatches: {ball_stats['ball_low_mismatch']}")
    print(f"Grid counts: total={grid_stats['total']}, red_beats_split={grid_stats['red_beats_split']}, "
          f"red_beats_C9={grid_stats['red_beats_C9']}, ties={grid_stats['red_ties_C9']}, "
          f"loses_C9={grid_stats['red_loses_C9']}")
    print(f"Timing: optimization={OPT_TIME:.4f}s, interpolation={INTERP_TIME:.4f}s")
    print(f"Elapsed seconds: {dt:.3f}")
    if FAIL_MESSAGES:
        print("Failure messages:")
        for m in FAIL_MESSAGES[:30]:
            print("  -", m)
        sys.exit(1)
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
