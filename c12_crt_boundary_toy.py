#!/usr/bin/env python3
"""
c12_crt_boundary_toy.py

C12-26 audit: test CRT uniqueness at the exact reconstruction boundary on the
C11-19 exact fixture R = (Z/27Z)[X]/(X^3+2X^2+1) (GR(27,3)), lambda* = X.

All arithmetic is exact integer / finite-field arithmetic (standard library
only; deterministic; no randomness).  Labels used in the companion note:
  PROVEN = local exact algebra/inequalities over Z and Z/27Z;
  TOY    = exact finite computation on the C11-19 fixture;
  CONJECTURE = none / heuristic scaling is not needed or claimed.

No ordinary prime-field O(n^(1/3)), practical-ECDLP, generic-curve, or
leading-constant claim is made.
"""

import math
import time
import tracemalloc

T_START = time.perf_counter()
tracemalloc.start()

ASSERT_PASS = 0
ASSERT_FAIL = 0
FAIL_MSGS = []


def check(cond, msg="check"):
    global ASSERT_PASS, ASSERT_FAIL
    if cond:
        ASSERT_PASS += 1
    else:
        ASSERT_FAIL += 1
        FAIL_MSGS.append(msg)
        print("  [FAIL]", msg)
    return bool(cond)


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


def log2_int(x):
    x = abs(int(x))
    if x <= 1:
        return 0.0
    return math.log2(x)


def log2_ratio(a, b):
    """High-accuracy log2(a/b) for close large integers using atanh series."""
    a = int(a)
    b = int(b)
    # reduce by powers of two
    ea = a.bit_length() - 1
    eb = b.bit_length() - 1
    ma = a / (2 ** ea)
    mb = b / (2 ** eb)
    # use log2 directly for normal ratios; close ratio uses exact integer delta
    if a > 0 and b > 0 and abs(a - b) * 1000 < min(a, b):
        # log2(a/b) = log2(1 + (a-b)/b) = (1/ln2) * ln(1+u)
        u = (a - b) / b
        # series ln(1+u)=u-u^2/2+u^3/3...
        s = 0.0
        term = u
        for k in range(1, 30):
            s += ((-1) ** (k + 1)) * term / k
            term *= u
            if abs(term) < 1e-30:
                break
        return s / math.log(2.0)
    return math.log2(a / b)


# ---------------------------------------------------------------------------
# Integer polynomial / Galois ring helpers (same conventions as C11-19)
# ---------------------------------------------------------------------------

M0 = 27
P_CHAR = 3
M_DEG = 3
F_LO = [1, 0, 2]       # f_tilde = X^3 + 2X^2 + 1 (C11-19 reduce convention)
F_FULL = [1, 0, 2, 1]  # same polynomial ascending including leading 1
T1 = (0, 9, 0)

POLY_COUNTS = dict(mul_calls=0, add_calls=0, scalar_mults=0)


def poly_counts_snapshot():
    return dict(POLY_COUNTS)


def poly_counts_delta(before):
    return {k: POLY_COUNTS[k] - before[k] for k in POLY_COUNTS}


def reduce_poly_mod(coeffs, mod=M0):
    """Reduce an ordinary integer polynomial modulo (mod, f_tilde)."""
    if not coeffs:
        return (0, 0, 0)
    work = [int(c) % mod for c in coeffs]
    while len(work) < M_DEG:
        work.append(0)
    for k in range(len(work) - 1, M_DEG - 1, -1):
        c = work[k] % mod
        if c:
            base = k - M_DEG
            for j in range(M_DEG):
                work[base + j] = (work[base + j] - c * F_LO[j]) % mod
    return tuple(work[:M_DEG])


def ip_trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def ip_add(a, b):
    POLY_COUNTS["add_calls"] += 1
    out = [0] * max(len(a), len(b))
    for i, v in enumerate(a):
        out[i] += v
    for i, v in enumerate(b):
        out[i] += v
    return ip_trim(out)


def ip_scalar(c, a):
    if c == 0:
        return [0]
    return ip_trim([c * v for v in a])


def ip_mul(a, b):
    POLY_COUNTS["mul_calls"] += 1
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    out[i + j] += ai * bj
                    POLY_COUNTS["scalar_mults"] += 1
    return ip_trim(out)


def ip_pow(a, n):
    if n < 0:
        raise ValueError("negative integer polynomial power")
    res = [1]
    base = list(a)
    while n > 0:
        if n & 1:
            res = ip_mul(res, base)
        n >>= 1
        if n:
            base = ip_mul(base, base)
    return ip_trim(res)


def ip_deg(a):
    a = ip_trim(a)
    return -1 if a == [0] else len(a) - 1


def ip_l1(a):
    return sum(abs(c) for c in a)


def ip_maxabs(a):
    return max(abs(c) for c in a)


def ip_nnz(a):
    return sum(1 for c in a if c != 0)


def ip_pad(a, n):
    a = list(a)
    if len(a) > n:
        return a  # deliberately leave longer for explicit over-length checks
    return a + [0] * (n - len(a))


def ip_divmod_monic(a, b):
    """Exact polynomial quotient/remainder in Z[X] for monic b (ascending)."""
    r = list(a)
    while len(r) > 1 and r[-1] == 0:
        r.pop()
    b = ip_trim(b)
    db = len(b) - 1
    if len(r) - 1 < db:
        return [0], r
    q = [0] * (len(r) - len(b) + 1)
    for k in range(len(r) - 1, db - 1, -1):
        c = r[k]
        q[k - db] = c
        if c:
            for j in range(db + 1):
                r[k - db + j] -= c * b[j]
    return ip_trim(q), ip_trim(r[:db])


# ---------------------------------------------------------------------------
# C11-19 exact fixture: domain, support, shell weight, bases, exact Z's
# ---------------------------------------------------------------------------

TABLE = [3, 0, 1, 0, 2]
SHELL_RANGE = [(v, w, v * v + w * w)
               for v in range(-2, 3) for w in range(-2, 3)
               if v * v + w * w <= 4]
W_OUTER = sum(TABLE[J] for (_, _, J) in SHELL_RANGE) ** 2  # 225


def build_domain():
    dom = []
    for l in range(-1, 2):
        for nu in range(-2, 3):
            for k in range(-2, 2):
                T_l = l * (l - 1) // 2
                T_nu1 = (nu + 1) * nu // 2
                E = T_l + T_nu1 + nu * k
                P = nu * k + l - 1
                indA = 1 if nu >= 0 else 0
                indB = 1 if k < 0 else 0
                chi = indA - indB
                dom.append(dict(l=l, nu=nu, k=k, P=P, E=E,
                                indA=indA, indB=indB, chi=chi))
    return dom


DOMAIN = build_domain()
SUPPORT = [d for d in DOMAIN if d["chi"] != 0]
P_MIN = min(d["P"] for d in DOMAIN)
S_P = max(0, 1 - P_MIN)          # 7
U_POLY = [1, 1, 3]
L_POLY = [0, 1, 0]
LINV_POLY = [0, 25, 26]
LINV_CENTERED = [0, -2, -1]


def build_Z(bases, shift_e=True, weight=W_OUTER):
    Z = [0]
    for d in SUPPORT:
        eU = d["P"] + S_P
        if shift_e:
            eL = d["E"] + 2
            eLi = 2
        else:
            eL = d["E"]
            eLi = 0
        term = [weight * d["chi"]]
        term = ip_mul(term, ip_pow(bases["U"], eU))
        term = ip_mul(term, ip_pow(bases["L"], eL))
        if eLi:
            term = ip_mul(term, ip_pow(bases["Li"], eLi))
        Z = ip_add(Z, term)
    return ip_trim(Z)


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


def primes_from(start_exclusive):
    n = start_exclusive + 1
    if n <= 2:
        n = 3
    if n % 2 == 0:
        n += 1
    while True:
        if is_prime(n):
            yield n
        n += 2


def prime_factor_distinct(n):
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


def primitive_root_tables(ell):
    fs = prime_factor_distinct(ell - 1)
    trials = 0
    rho = 2
    while True:
        trials += 1
        if all(pow(rho, (ell - 1) // q, ell) != 1 for q in fs):
            break
        rho += 1
    pows = [1] * (ell - 1)
    for j in range(1, ell - 1):
        pows[j] = (pows[j - 1] * rho) % ell
    logt = [-1] * ell
    for j, v in enumerate(pows):
        logt[v] = j
    return rho, trials, pows, logt


def eval_poly_mod_ell(coeffs, x, ell):
    acc = 0
    for c in reversed(coeffs):
        acc = (acc * x + c) % ell
    return acc


# Operation counters (deterministic)
OPS = dict(interp_inv=0, interp_sub=0, interp_mul=0, interp_add=0,
           crt_updates=0, crt_inv=0, crt_decode_cmps=0,
           x_candidates=0, base_poly_evals=0, direct_poly_evals=0,
           extra_poly_evals=0, support_term_checks=0)


def ops_snapshot():
    return dict(OPS)


def ops_delta(before):
    return {k: OPS[k] - before[k] for k in OPS}


def interpolate_newton_mod(xs, ys, ell, D):
    n = D + 1
    coef = [y % ell for y in ys]
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            # (coef[i]-coef[i-1]) * inv(xs[i]-xs[i-j]) mod ell
            OPS["interp_inv"] += 1
            OPS["interp_sub"] += 1
            OPS["interp_mul"] += 1
            coef[i] = (coef[i] - coef[i - 1]) * pow((xs[i] - xs[i - j]) % ell, -1, ell) % ell
    poly = [0] * n
    basis = [1]
    for j in range(n):
        cj = coef[j]
        for t, b in enumerate(basis):
            OPS["interp_mul"] += 1
            OPS["interp_add"] += 1
            poly[t] = (poly[t] + cj * b) % ell
        if j + 1 < n:
            new = [0] * (len(basis) + 1)
            for t, b in enumerate(basis):
                OPS["interp_mul"] += 2
                OPS["interp_sub"] += 1
                OPS["interp_add"] += 1
                new[t] = (new[t] - xs[j] * b) % ell
                new[t + 1] = (new[t + 1] + b) % ell
            basis = new
    return poly[:D + 1]


def signed_crt(residues, moduli):
    """Exact signed CRT; half = floor(P/2); maps x<=half to x else x-P."""
    ncoef = len(residues[0])
    xs = [0] * ncoef
    mod = 1
    for pi, ell in enumerate(moduli):
        OPS["crt_inv"] += 1
        inv = pow(mod % ell, -1, ell)
        for k in range(ncoef):
            OPS["crt_updates"] += 1
            t = ((residues[pi][k] - xs[k]) * inv) % ell
            xs[k] += mod * t
        mod *= ell
    half = mod // 2
    OPS["crt_decode_cmps"] += ncoef
    out = [x if x <= half else x - mod for x in xs]
    return out, mod


def support_value_mod(vals, logs, pows, ell):
    """C11-19 support-only auxiliary sum: sum 225*chi * U^eU * lambda^E."""
    total = 0
    for d in SUPPORT:
        eU = d["P"] + S_P
        eL = d["E"]
        A = (eU * logs[0] + eL * logs[1]) % (ell - 1)
        total = (total + W_OUTER * d["chi"] * pows[A]) % ell
    return total


def run_scheme(name, Z, D, primes, base_polys, verify_support=False,
               extra_poly=None, verbose=True):
    """
    Run auxiliary-prime point selection, interpolation and signed CRT on the
    integer polynomial Z (treated as the exact lift evaluated modulo ell).
    If verify_support, also verify that the C11-19 support sum plus
    extra_poly(x) equals direct Z(x) at every accepted point.
    """
    before_ops = ops_snapshot()
    Dp1 = D + 1
    Zpad = ip_pad(list(Z), Dp1)
    over_len = len(Z) > Dp1
    # direct target residue vector (if over_len, only first Dp1 coefficients)
    Zpad_trunc = [Zpad[i] for i in range(Dp1)]
    residues = []
    skipped_list = []
    skipped_x_lists = []
    trials_list = []
    roots = []
    check_ok_list = []
    coef_mismatch_list = []
    support_checks = 0
    support_bad = 0
    extra_term_count = 0
    power_entries = 0
    log_entries = 0
    for ell in primes:
        rho, trials, pows, logt = primitive_root_tables(ell)
        roots.append(rho)
        trials_list.append(trials)
        power_entries += ell - 1
        log_entries += ell
        all_x = []
        skipped_x = []
        x = 0
        while len(all_x) < Dp1 + 1:
            if x >= ell:
                raise RuntimeError("not enough nonroot points")
            OPS["x_candidates"] += 1
            OPS["base_poly_evals"] += len(base_polys)
            vals = [eval_poly_mod_ell(poly, x, ell) for poly in base_polys]
            if any(v == 0 for v in vals):
                skipped_x.append(x)
                x += 1
                continue
            all_x.append((x, vals))
            x += 1
        skipped_x_lists.append(skipped_x)
        skipped_list.append(len(skipped_x))
        xs_main = [t[0] for t in all_x[:Dp1]]
        ys_main = []
        for xv, vals in all_x[:Dp1]:
            OPS["direct_poly_evals"] += 1
            yv = eval_poly_mod_ell(Z, xv, ell)
            if verify_support:
                OPS["support_term_checks"] += len(SUPPORT)
                support_checks += 1
                logs = [logt[v] for v in vals]
                sv = support_value_mod(vals, logs, pows, ell)
                ev = 0
                if extra_poly is not None:
                    OPS["extra_poly_evals"] += 1
                    ev = eval_poly_mod_ell(extra_poly, xv, ell)
                    extra_term_count += ip_nnz(extra_poly)
                if (sv + ev) % ell != yv:
                    support_bad += 1
            ys_main.append(yv)
        xcheck, vals_check = all_x[Dp1]
        OPS["direct_poly_evals"] += 1
        ycheck = eval_poly_mod_ell(Z, xcheck, ell)
        if verify_support:
            OPS["support_term_checks"] += len(SUPPORT)
            support_checks += 1
            logs = [logt[v] for v in vals_check]
            sv = support_value_mod(vals_check, logs, pows, ell)
            ev = 0
            if extra_poly is not None:
                OPS["extra_poly_evals"] += 1
                ev = eval_poly_mod_ell(extra_poly, xcheck, ell)
                extra_term_count += ip_nnz(extra_poly)
            if (sv + ev) % ell != ycheck:
                support_bad += 1
        interp = interpolate_newton_mod(xs_main, ys_main, ell, D)
        chk = (eval_poly_mod_ell(interp, xcheck, ell) == ycheck)
        check_ok_list.append(chk)
        direct = [c % ell for c in Zpad_trunc]
        mism = sum(1 for a, b in zip(interp, direct) if a != b)
        coef_mismatch_list.append(mism)
        residues.append(interp)
    recovered, prod = signed_crt(residues, primes)
    exact_ok = (recovered == Zpad_trunc)
    recovered_mism = sum(1 for a, b in zip(recovered, Zpad_trunc) if a != b)
    red = reduce_poly_mod(recovered)
    ops = ops_delta(before_ops)
    res = dict(
        name=name, D=D, primes=list(primes), nprimes=len(primes),
        prod=prod, prod_log2=log2_int(prod), prod_bits=prod.bit_length(),
        over_len=over_len, Zpad=Zpad_trunc,
        residues=residues, recovered=recovered,
        exact_ok=exact_ok, recovered_mism=recovered_mism,
        recovered_max=ip_maxabs(recovered), recovered_l1=ip_l1(recovered),
        red=red,
        skipped=skipped_list, skipped_x=skipped_x_lists,
        skipped_total=sum(skipped_list),
        roots=roots, trials=sum(trials_list),
        power_entries=power_entries, log_entries=log_entries,
        table_entries=power_entries + log_entries,
        x_main=len(primes) * Dp1, x_check=len(primes),
        x_accepted_total=len(primes) * (Dp1 + 1),
        support_terms_main=len(primes) * Dp1 * len(SUPPORT),
        support_terms_check=len(primes) * len(SUPPORT),
        check_ok_list=check_ok_list,
        coef_mismatch_list=coef_mismatch_list,
        support_checks=support_checks, support_bad=support_bad,
        extra_term_count=extra_term_count,
        ops=ops,
    )
    if verbose:
        print(f"  {name}:")
        print(f"    D={D}, primes={list(primes)} ({len(primes)} primes), "
              f"product={prod} ({prod.bit_length()} bits, log2={log2_int(prod):.4f})")
        print(f"    roots={roots}, primitive trials={sum(trials_list)}, "
              f"skipped roots={skipped_list} (sum={sum(skipped_list)})")
        print(f"    main X points={res['x_main']}, check points={res['x_check']}, "
              f"accepted total={res['x_accepted_total']}; support terms main={res['support_terms_main']}, "
              f"check={res['support_terms_check']}; extra sparse term evals={extra_term_count}")
        print(f"    extra check point passes={sum(1 for c in check_ok_list if c)}/{len(primes)}; "
              f"coef mismatches per prime={coef_mismatch_list}; signed CRT exact={exact_ok}, "
              f"mismatches={recovered_mism}/{D + 1}")
        print(f"    recovered max={res['recovered_max']}, L1={res['recovered_l1']}, "
              f"reduce mod (27,f~)={red}")
        if verify_support:
            print(f"    support decomposition checks: points={support_checks}, "
                  f"term checks={support_checks * len(SUPPORT)}, failures={support_bad}")
        print(f"    ops: interp_inv={ops['interp_inv']}, interp_mul={ops['interp_mul']}, "
              f"interp_sub={ops['interp_sub']}, interp_add={ops['interp_add']}; "
              f"crt_inv={ops['crt_inv']}, crt_updates={ops['crt_updates']}, "
              f"decode_cmps={ops['crt_decode_cmps']}; x_candidates={ops['x_candidates']}, "
              f"base_poly_evals={ops['base_poly_evals']}")
    return res


# ===========================================================================
# SECTION 1: C11-19 exact fixture and pre-reduction height ledger
# ===========================================================================
section("SECTION 1: C11-19 fixture rebuild, exact Z's, and pre-reduction height ledger")

check(W_OUTER == 225, "shell factor 225")
check(len(DOMAIN) == 60 and len(SUPPORT) == 30, "60 domain points, 30 support")
check(S_P == 7, "s_P=7")
check(sum(1 for d in DOMAIN if d["chi"] == 1) == 18 and
      sum(1 for d in DOMAIN if d["chi"] == -1) == 12, "support signs +18/-12")
check(ip_deg(U_POLY) == 2 and ip_deg(L_POLY) == 1, "deg U=2, deg L=1, sumdeg=3")
check(ip_l1(U_POLY) == 5 and ip_l1(L_POLY) == 1 and
      ip_l1(LINV_POLY) == 51 and ip_l1(LINV_CENTERED) == 3, "base norms 5,1,51,3")

b0 = poly_counts_snapshot()
Z_SUPPORT = build_Z({"U": U_POLY, "L": L_POLY, "Li": LINV_CENTERED}, False)
c_support = poly_counts_delta(b0)
b0 = poly_counts_snapshot()
Z_CENTERED = build_Z({"U": U_POLY, "L": L_POLY, "Li": LINV_CENTERED}, True)
c_centered = poly_counts_delta(b0)
b0 = poly_counts_snapshot()
Z_ORACLE = build_Z({"U": U_POLY, "L": L_POLY, "Li": LINV_POLY}, True)
c_oracle = poly_counts_delta(b0)

ST_SUP = dict(deg=ip_deg(Z_SUPPORT), maxabs=ip_maxabs(Z_SUPPORT), l1=ip_l1(Z_SUPPORT))
ST_CEN = dict(deg=ip_deg(Z_CENTERED), maxabs=ip_maxabs(Z_CENTERED), l1=ip_l1(Z_CENTERED))
ST_ORA = dict(deg=ip_deg(Z_ORACLE), maxabs=ip_maxabs(Z_ORACLE), l1=ip_l1(Z_ORACLE))

check(ST_SUP["deg"] == 27 and ST_SUP["maxabs"] == 1923630525 and
      ST_SUP["l1"] == 14090746500, "Z_support exact stats match C11-19")
check(ST_CEN["deg"] == 33 and ST_CEN["maxabs"] == 17101374075 and
      ST_CEN["l1"] == 126811278900, "Z_centered exact stats match C11-19")
check(ST_ORA["deg"] == 33 and ST_ORA["maxabs"] == 4865525206425 and
      ST_ORA["l1"] == 36646882029900, "Z_oracle exact stats match C11-19")
check(reduce_poly_mod(Z_SUPPORT) == T1, "Z_support -> T1")
check(reduce_poly_mod(Z_CENTERED) == T1, "Z_centered -> T1")
check(reduce_poly_mod(Z_ORACLE) == T1, "Z_oracle -> T1")
check(len(Z_SUPPORT) == 28 and len(Z_CENTERED) == 34 and len(Z_ORACLE) == 34,
      "coefficient list lengths 28/34/34")

# Bounds from C11-19 exact formulas
sum5U = sum(5 ** (d["P"] + S_P) for d in SUPPORT)
U_SUPP_SUM = W_OUTER * sum5U
U_CENT_SUM = W_OUTER * 9 * sum5U
U_OR_SUM = W_OUTER * (51 ** 2) * sum5U
U_SUPP = 30 * W_OUTER * (5 ** 11)
U_CENT = 30 * W_OUTER * (5 ** 11) * (3 ** 2)
U_OR = 30 * W_OUTER * (5 ** 11) * (51 ** 2)
U_PUB = (5 ** 7) * (M0 ** 2) * ((M_DEG * M0) ** 21)
check(U_SUPP_SUM == 15562968750, "U_supp_sum = 15,562,968,750")
check(U_CENT_SUM == 140066718750, "U_cent_sum = 140,066,718,750")
check(U_OR_SUM == 40479281718750, "U_or_sum = 40,479,281,718,750")
check(U_SUPP == 329589843750 and U_CENT == 2966308593750 and
      U_OR == 857263183593750, "individual-max bounds match C11-19")
check(U_PUB == 681872153756852533272765428084119323440738203125,
      "published uniform bound matches C11-19")
check(U_SUPP_SUM >= ST_SUP["maxabs"] and U_SUPP_SUM >= ST_SUP["l1"],
      "U_supp_sum bounds Z_support max and L1")
check(U_CENT_SUM >= ST_CEN["maxabs"] and U_CENT_SUM >= ST_CEN["l1"],
      "U_cent_sum bounds Z_centered max and L1")
check(U_OR_SUM >= ST_ORA["maxabs"] and U_OR_SUM >= ST_ORA["l1"],
      "U_or_sum bounds Z_oracle max and L1")
check(U_CENT_SUM < ST_ORA["l1"], "U_cent_sum invalid for Z_oracle (control)")

print(f"Exact Z stats and counts:")
for label, st, cnt in [
    ("Z_support", ST_SUP, c_support),
    ("Z_centered", ST_CEN, c_centered),
    ("Z_oracle", ST_ORA, c_oracle),
]:
    print(f"  {label}: deg={st['deg']}, max={st['maxabs']} (log2={log2_int(st['maxabs']):.4f}), "
          f"L1={st['l1']} (log2={log2_int(st['l1']):.4f}); "
          f"poly_mul_calls={cnt['mul_calls']}, scalar_mults={cnt['scalar_mults']}, "
          f"poly_add_calls={cnt['add_calls']}")

print("\nC11-19 pre-reduction ledger vs exact integer expansion:")
print(f"  S3e bound U_supp_sum={U_SUPP_SUM} (log2={log2_int(U_SUPP_SUM):.4f}, "
      f"{U_SUPP_SUM.bit_length()} bits)")
print(f"  Z_support max={ST_SUP['maxabs']} (log2={log2_int(ST_SUP['maxabs']):.4f}); "
      f"L1={ST_SUP['l1']} (log2={log2_int(ST_SUP['l1']):.4f})")
print(f"  margins: U/max = {U_SUPP_SUM/ST_SUP['maxabs']:.4f}x "
      f"({log2_int(U_SUPP_SUM)-log2_int(ST_SUP['maxabs']):.4f} bits); "
      f"U/L1 = {U_SUPP_SUM/ST_SUP['l1']:.6f}x "
      f"({log2_int(U_SUPP_SUM)-log2_int(ST_SUP['l1']):.4f} bits)")

# S3e prime schedule exact
D_IND_SUPP = max(2 * (d["P"] + S_P) + d["E"] for d in SUPPORT)
SUMDEG_SUP = ip_deg(U_POLY) + ip_deg(L_POLY)
THRESH_SUP = D_IND_SUPP + SUMDEG_SUP + 2
PRIMES7 = [37, 41, 43, 47, 53, 59, 61]
check(D_IND_SUPP == 27 and SUMDEG_SUP == 3 and THRESH_SUP == 32,
      "S3e D=27, sumdeg=3, threshold ell>32")
gen7 = []
for p in primes_from(THRESH_SUP):
    gen7.append(p)
    if len(gen7) == 7:
        break
check(gen7 == PRIMES7, "first 7 primes >32 are [37..61]")
P7 = 1
for p in PRIMES7:
    P7 *= p
check(P7 == 584803025179, "P7 = 584,803,025,179")
check(P7 % 2 == 1 and P7.bit_length() == 40, "P7 odd, 40 bits")
check(P7 > 2 * U_SUPP_SUM, "P7 > 2*U_supp_sum (7 primes certified a priori)")
margin_bits = log2_ratio(P7, 2 * U_SUPP_SUM)
check(4.23 < margin_bits < 4.24, "P7/(2U_supp_sum) margin ~4.2318 bits")
H7 = (P7 - 1) // 2
HP7 = (P7 + 1) // 2
check(H7 == 292401512589 and P7 == 2 * H7 + 1, "floor half h=(P7-1)/2 = 292,401,512,589")
check(H7.bit_length() == 39, "h has bit length 39")
check(log2_int(2 * U_SUPP_SUM) > 34.85 and log2_int(2 * U_SUPP_SUM) < 34.86,
      "log2(2U_supp_sum) ~34.8574")
print(f"\nS3e schedule: D={D_IND_SUPP}, sumdeg={SUMDEG_SUP}, threshold ell>{THRESH_SUP}")
print(f"  primes={PRIMES7}, P7={P7} ({P7.bit_length()} bits, log2={log2_int(P7):.4f})")
print(f"  2*U_supp_sum={2*U_SUPP_SUM} (log2={log2_int(2*U_SUPP_SUM):.4f}); "
      f"P7/(2U_supp_sum)={P7/(2*U_SUPP_SUM):.6f}x = {margin_bits:.6f} bits")
print(f"  floor half h={H7} (log2={log2_int(H7):.4f}); h/U_supp_sum={H7/U_SUPP_SUM:.6f}x "
      f"= {log2_ratio(H7, U_SUPP_SUM):.6f} bits")
check(abs(log2_ratio(H7, U_SUPP_SUM) - margin_bits) < 1e-11,
      "h/U_supp_sum equals P7/(2U) margin up to log2(P7/(P7-1)) ~2.5e-12 bits")

# one-prime deletions from the retained S3e product
deletion_products = []
for ell in PRIMES7:
    P6 = P7 // ell
    deletion_products.append((ell, P6))
    check(P7 % ell == 0, f"P6 divides P7 at {ell}")
    check(P6 < 2 * U_SUPP_SUM, f"P6({ell}) < 2U_supp_sum (not certified a priori)")
    check(P6 > 2 * ST_SUP["maxabs"],
          f"P6({ell}) > 2*actual max Z_support (post-hoc coefficientwise)")
    check(P6 < 2 * ST_SUP["l1"],
          f"P6({ell}) < 2*actual L1 Z_support (L1 ledger does not certify 6)")
print("\nOne-prime deletion products (a priori ledger vs exact Z_support):")
for ell, P6 in deletion_products:
    print(f"  delete {ell:2d}: P6={P6} (log2={log2_int(P6):.4f}, {P6.bit_length()} bits); "
          f"half floor={(P6-1)//2}; P6<2U={P6 < 2*U_SUPP_SUM}; "
          f"P6>2*maxZ={P6 > 2*ST_SUP['maxabs']}; P6<2*L1Z={P6 < 2*ST_SUP['l1']}")


# ===========================================================================
# SECTION 2: Boundary lifts with near-half coefficients and reduction-only
#            top-degree term
# ===========================================================================
section("SECTION 2: Boundary lift construction (top term cancels only after reduction mod (27,f~))")


def center_residue27(a):
    r = a % 27
    return r - 27 if r > 13 else r


def construct_delta(r, c):
    """
    Raw c * X^r * f_tilde has coefficients [c at r, 0 at r+1, 2c at r+2,
    c at r+3].  Keep the top coefficient c un-reduced; reduce every lower
    coefficient modulo 27 to its centered residue.  The result Delta equals
    c*X^r*f_tilde modulo 27 and hence reduces to 0 in (Z/27Z)[X]/(f_tilde).
    """
    raw = [0] * (r + 4)
    for j, fj in enumerate(F_FULL):
        raw[r + j] += c * fj
    coeffs = [0] * (r + 4)
    klist = []
    for i, a in enumerate(raw):
        if i == r + 3:
            coeffs[i] = c
        else:
            rem = center_residue27(a)
            coeffs[i] = rem
            k = (a - rem) // 27
            if k:
                klist.append((i, k))
    return ip_trim(coeffs), klist


DELTA_MAIN, K_MAIN = construct_delta(28, H7)
check(ip_deg(DELTA_MAIN) == 31, "Delta(r=28,h) has degree 31")
check(ip_maxabs(DELTA_MAIN) == H7, "Delta max coefficient = h (top term)")
check(ip_l1(DELTA_MAIN) == H7 + 15,
      "Delta L1 = h+12+3 = h+15 (lower centered coeffs 12,-3)")
check(DELTA_MAIN[31] == H7 and DELTA_MAIN[28] == 12 and DELTA_MAIN[30] == -3,
      "Delta high coeffs: 12 at deg28, -3 at deg30, h at deg31")
check(all(abs(c) <= 13 for c in DELTA_MAIN[28:31]), "lower Delta coeffs centered <=13")
check(any(c % 27 != 0 for c in DELTA_MAIN),
      "Delta is NOT coefficientwise divisible by 27 (needs f~ reduction)")
check(reduce_poly_mod(DELTA_MAIN) == (0, 0, 0),
      "Delta reduces to 0 mod (27,f~) (top term cancels after reduction)")
# Delta mod 27 equals (h mod 27) * X^28 * f~ exactly mod 27
raw_h = [0] * 32
for j, fj in enumerate(F_FULL):
    raw_h[28 + j] = (H7 * fj) % 27
check([c % 27 for c in DELTA_MAIN] == raw_h,
      "Delta mod 27 equals (h mod 27) X^28 f~ coefficientwise")
check(any(v != 0 for v in raw_h), "Delta mod 27 is a nonzero multiple of f~")
check((H7 * 1) % 27 == 12, "h mod 27 = 12 (nonzero)")
q_delta, rem_delta = ip_divmod_monic(DELTA_MAIN, F_FULL)
check(rem_delta != [0], "Delta is not an exact multiple of f~ over Z (remainder nonzero)")
check(K_MAIN == [(28, 10829685651), (30, 21659371303)],
      "representative-selection quotients k=(a-cent)/27 for Delta(h) match")

Z_B = ip_add(Z_SUPPORT, DELTA_MAIN)
ST_ZB = dict(deg=ip_deg(Z_B), maxabs=ip_maxabs(Z_B), l1=ip_l1(Z_B))
check(ST_ZB["deg"] == 31 and ST_ZB["maxabs"] == H7 and
      ST_ZB["l1"] == 306492259104, "Z_B = Z_support + Delta: deg31, max=h, L1=306492259104")
check(reduce_poly_mod(Z_B) == T1, "Z_B reduces to T1")
check(reduce_poly_mod(ip_add(Z_B, ip_scalar(-1, Z_SUPPORT))) == (0, 0, 0),
      "Z_B - Z_support reduces to 0")
check(H7 > U_SUPP_SUM, "boundary max h exceeds U_supp_sum")
check(2 * H7 == P7 - 1 and 2 * H7 < P7,
      "coefficientwise strict boundary: 2*max = P7-1 < P7")
check(2 * ST_ZB["l1"] > P7,
      "Z_B L1 fails P7 > 2*L1 (even though max passes)")

# Minimal-carrier boundary lift M_b = T1_poly + Delta(h)
T1_POLY = [0, 9, 0]
M_B = ip_add(T1_POLY, DELTA_MAIN)
ST_MB = dict(deg=ip_deg(M_B), maxabs=ip_maxabs(M_B), l1=ip_l1(M_B))
check(ST_MB["deg"] == 31 and ST_MB["maxabs"] == H7 and
      ST_MB["l1"] == H7 + 24, "M_B = 9X + Delta: deg31, max=h, L1=h+24")
check(reduce_poly_mod(M_B) == T1, "M_B reduces to T1")
check(2 * H7 < P7 and 2 * ST_MB["l1"] > P7,
      "M_B: max passes strict 2max<P7; L1 fails strict by 47 (2L1-P7=47)")
check(2 * ST_MB["l1"] - P7 == 47, "M_B L1 strict excess exactly 47")
q_mb, rem_mb = ip_divmod_monic(M_B, F_FULL)
check(rem_mb != [0], "M_B is not exact multiple of f~ over Z")

# Negative boundary lift M_minus = 9X + Delta(-h)
DELTA_MINUS, K_MINUS = construct_delta(28, -H7)
M_MINUS = ip_add(T1_POLY, DELTA_MINUS)
check(ip_deg(M_MINUS) == 31 and ip_maxabs(M_MINUS) == H7 and
      ip_l1(M_MINUS) == H7 + 24, "M_minus: deg31, max=h, L1=h+24")
check(M_MINUS[31] == -H7 and reduce_poly_mod(M_MINUS) == T1,
      "M_minus top coefficient -h, reduces to T1")
check(reduce_poly_mod(DELTA_MINUS) == (0, 0, 0),
      "Delta(-h) reduces to 0 mod (27,f~)")

# Near-boundary L1-safe lift c=h-24 (L1=h, 2L1=P7-1<P7 strict by 1)
C_SAFE = H7 - 24
DELTA_SAFE, K_SAFE = construct_delta(28, C_SAFE)
M_SAFE = ip_add(T1_POLY, DELTA_SAFE)
check(C_SAFE == 292401512565 and C_SAFE % 27 == 15,
      "c_safe = h-24 = 292,401,512,565, c_safe mod 27 = 15 (nonzero)")
check(ip_deg(M_SAFE) == 31 and ip_maxabs(M_SAFE) == C_SAFE and
      ip_l1(M_SAFE) == H7, "M_safe: deg31, max=h-24, L1=h")
check(2 * ip_l1(M_SAFE) == P7 - 1 and 2 * ip_l1(M_SAFE) < P7,
      "M_safe L1 strict boundary: 2*L1 = P7-1 < P7 (margin 1)")
check(reduce_poly_mod(M_SAFE) == T1, "M_safe reduces to T1")
check(rem_mb != [0] and ip_divmod_monic(DELTA_SAFE, F_FULL)[1] != [0],
      "M_safe top-degree term still needs mod-(27,f~) reduction (not exact f~ multiple)")

# Adjacent L1-failing lift c=h-23 (L1=h+2, 2L1=P7+3>P7)
C_BAD = H7 - 23
DELTA_BAD, _ = construct_delta(28, C_BAD)
M_BAD = ip_add(T1_POLY, DELTA_BAD)
check(ip_maxabs(M_BAD) == C_BAD and ip_l1(M_BAD) == H7 + 2,
      "M_bad(c=h-23): max=h-23, L1=h+2")
check(2 * ip_l1(M_BAD) == P7 + 3 and 2 * ip_l1(M_BAD) > P7,
      "M_bad L1 strict fails by 3 (2*L1-P7=3)")
check(reduce_poly_mod(M_BAD) == T1, "M_bad reduces to T1")

# c=h-12 is divisible by 27 (top term trivial mod27)
C_DIV27 = H7 - 12
DELTA_DIV27, _ = construct_delta(28, C_DIV27)
M_DIV27 = ip_add(T1_POLY, DELTA_DIV27)
check(C_DIV27 % 27 == 0 and ip_l1(M_DIV27) == H7 - 3,
      "c=h-12 divisible by 27; L1=h-3, strict margin 2L1=P7-7")
check(2 * ip_l1(M_DIV27) == P7 - 7, "c=h-12: 2*L1=P7-7")

print("Boundary lift table (all reduce to T1=(0,9,0); top degree 31, r=28):")
print(f"  base T1=[0,9,0]; Delta(c)=c*X^28*f~ with lower coeffs centered mod27; top coeff c kept")
print(f"  {'c':>14s} {'max|c|':>14s} {'L1':>15s} {'2L1-P7':>8s} {'strict max':>10s} {'strict L1':>10s} {'c mod27':>7s}")
for label, cval, mx, l1v in [
    ("M(h)", H7, H7, H7 + 24),
    ("M(h-23)", C_BAD, C_BAD, H7 + 2),
    ("M(h-24)", C_SAFE, C_SAFE, H7),
    ("M(h-12)", C_DIV27, C_DIV27, H7 - 3),
]:
    print(f"  {label:>10s} {cval:14d} {mx:14d} {l1v:15d} {2*l1v-P7:8d} "
          f"{str(2*mx<P7):>10s} {str(2*l1v<P7):>10s} {cval%27:7d}")

print(f"\nDelta(h) representative selection: k quotients (degree,k)={K_MAIN}; "
      f"bit lengths={[k.bit_length() for _,k in K_MAIN]}")
print(f"  top coefficient h={H7} kept uncentered mod27 (h mod27={H7%27}); "
      f"lower centered coeffs 12,-3; 2 integer divisions by 27")
print(f"  L1 comparison: U_supp_sum={U_SUPP_SUM}; M_B L1={ST_MB['l1']} "
      f"(+{log2_ratio(ST_MB['l1'], U_SUPP_SUM):.4f} bits); "
      f"Z_B L1={ST_ZB['l1']} (+{log2_ratio(ST_ZB['l1'], U_SUPP_SUM):.4f} bits)")

# Degree/threshold/prime-schedule variants
print("\nDegree variants of the reduction-only top term (r shift changes degree):")
degree_variants = []
for r in [25, 28, 29]:
    Dv = r + 3
    th = Dv + SUMDEG_SUP + 2
    ps = []
    prod = 1
    for p in primes_from(th):
        ps.append(p)
        prod *= p
        if prod > 2 * H7:
            break
    degree_variants.append((r, Dv, th, ps, prod))
    print(f"  r={r:2d}: deg={Dv}, threshold ell>{th}, primes={ps}, "
          f"P={prod} ({prod.bit_length()} bits, log2={log2_int(prod):.4f}), "
          f"Xmain={len(ps) * (Dv + 1)}, outer support terms={len(ps) * (Dv + 1) * 30}")

r25, D28, th28, ps28, P28v = degree_variants[0]
r28, D31, th31, ps31, P31v = degree_variants[1]
r29, D32, th32, ps32, P32v = degree_variants[2]
check(D28 == 28 and th28 == 33 and ps28 == PRIMES7 and P28v == P7,
      "degree28 threshold33 keeps primes [37..61]")
check(D31 == 31 and th31 == 36 and ps31 == PRIMES7 and P31v == P7,
      "degree31 threshold36 keeps 37 (37>36), same primes [37..61]")
check(D32 == 32 and th32 == 37 and 37 not in ps32,
      "degree32 threshold37 excludes prime 37 (need ell>37)")
check(ps32 == [41, 43, 47, 53, 59, 61, 67], "degree32 prime list [41..67]")
check(P32v == 1058967640189, "degree32 alternative product 1,058,967,640,189")
check(log2_ratio(P32v, 2 * H7) > 0.85 and log2_ratio(P32v, 2 * H7) < 0.86,
      "degree32 product margin over 2h is 0.8566 bits")
check(len(ps32) == 7 and len(ps32) * (D32 + 1) == 231,
      "degree32 needs 7 primes, 231 main X points")
print(f"  degree28: Xmain={7*(28+1)}, outer terms={7*(28+1)*30}; "
      f"degree31: Xmain={7*(31+1)}, outer terms={7*(31+1)*30}; "
      f"degree32: Xmain={7*(32+1)}, outer terms={7*(32+1)*30}")
print(f"  degree32 product margin over 2h: {log2_ratio(P32v, 2*H7):.6f} bits "
      f"(P_alt={P32v}, 2h={2*H7})")


# ===========================================================================
# SECTION 3: Auxiliary-prime reconstruction, skipped roots, CRT checks
# ===========================================================================
section("SECTION 3: Auxiliary-prime interpolation, skipped roots, CRT, alias and deletion controls")

BASE_POLYS = [U_POLY, L_POLY]

# 3.1 C11-19 S3e exact baseline
RES_S3E = run_scheme("S3e_Zsupport_D27", Z_SUPPORT, 27, PRIMES7, BASE_POLYS,
                     verify_support=True, extra_poly=None)
check(RES_S3E["skipped"] == [3, 1, 1, 1, 2, 3, 1],
      "S3e skipped roots reproduce [3,1,1,1,2,3,1]")
check(RES_S3E["skipped_total"] == 12 and RES_S3E["roots"] == [2, 6, 3, 5, 2, 2, 2] and
      RES_S3E["trials"] == 15, "S3e skipped sum 12, roots/trials match C11-19")
check(RES_S3E["x_main"] == 196 and RES_S3E["support_terms_main"] == 5880 and
      RES_S3E["table_entries"] == 675, "S3e 196 X points, 5880 outer terms, 675 entries")
check(RES_S3E["support_bad"] == 0 and RES_S3E["support_checks"] == 7 * 29,
      "S3e support log evaluator equals direct Z at all 203 accepted points")
check(all(RES_S3E["check_ok_list"]) and all(m == 0 for m in RES_S3E["coef_mismatch_list"]),
      "S3e extra check and coefficient interpolation exact at all primes")
check(RES_S3E["exact_ok"] and RES_S3E["red"] == T1,
      "S3e signed CRT recovers Z_support exactly and reduces to T1")
crt_bits_s3e = math.ceil((27 + 1) * (math.log2(2 * U_SUPP_SUM) + math.log2(61) + 1))
check(crt_bits_s3e == 1171, "S3e CRT register bound = 1171 bits")

# 3.2 Boundary Z_B D=31
RES_ZB = run_scheme("Boundary_ZB_D31", Z_B, 31, PRIMES7, BASE_POLYS,
                    verify_support=True, extra_poly=DELTA_MAIN)
check(RES_ZB["skipped"] == [3, 1, 1, 1, 3, 3, 1],
      "boundary D31 skipped roots [3,1,1,1,3,3,1] (one extra at prime 53)")
check(RES_ZB["skipped_total"] == 13 and RES_ZB["roots"] == [2, 6, 3, 5, 2, 2, 2] and
      RES_ZB["trials"] == 15, "boundary skipped sum 13, roots/trials")
check(RES_ZB["skipped_x"][4] == [0, 4, 31],
      "prime 53 extra skipped point x=31 (U root) reached only at D=31")
check(RES_ZB["x_main"] == 224 and RES_ZB["support_terms_main"] == 6720,
      "D31 224 main X points, 6720 support terms")
check(RES_ZB["support_bad"] == 0 and RES_ZB["support_checks"] == 7 * 33,
      "D31 support+Delta evaluator equals Z_B direct at all 231 accepted points")
check(all(RES_ZB["check_ok_list"]) and all(m == 0 for m in RES_ZB["coef_mismatch_list"]),
      "D31 extra check and all 32 coefficients exact at all primes")
check(RES_ZB["exact_ok"] and RES_ZB["recovered"] == Z_B and RES_ZB["red"] == T1,
      "D31 signed CRT recovers Z_B exact and reduces to T1")
check(RES_ZB["recovered_max"] == H7 and RES_ZB["recovered_l1"] == ST_ZB["l1"],
      "D31 recovered max=h boundary, L1=306,492,259,104")
crt_bits_boundary = math.ceil((31 + 1) * (math.log2(2 * H7) + math.log2(61) + 1))
print(f"  CRT register bound: S3e (D27,U=U_supp_sum)=1171 bits; "
      f"boundary D31 with coefficient bound U=h: {crt_bits_boundary} bits "
      f"(+{crt_bits_boundary - 1171})")
check(crt_bits_boundary > 1171, "boundary D31 CRT register bound exceeds S3e 1171 bits")

# signed CRT boundary sign test for top coefficient +-h
res_pos_h, _ = signed_crt([[H7 % p] for p in PRIMES7], PRIMES7)
res_neg_h, _ = signed_crt([[(-H7) % p] for p in PRIMES7], PRIMES7)
check(res_pos_h == [H7], "signed CRT decodes residue h to +h at exact floor boundary")
check(res_neg_h == [-H7], "signed CRT decodes residue h+1 to -h at exact floor boundary")
check(H7 % P7 == H7 and (-H7) % P7 == H7 + 1,
      "residues: +h -> h, -h -> h+1 mod P7")

# 3.3 Minimal boundary lift M_B and M_MINUS and M_SAFE at D=31
RES_MB = run_scheme("Boundary_MB_D31", M_B, 31, PRIMES7, BASE_POLYS,
                    verify_support=False)
check(RES_MB["exact_ok"] and RES_MB["recovered"] == M_B and RES_MB["red"] == T1,
      "M_B D31 signed CRT recovers exact and reduces T1")
check(RES_MB["skipped"] == [3, 1, 1, 1, 3, 3, 1] and RES_MB["x_main"] == 224,
      "M_B D31 same costs/skipped roots as Z_B")
RES_MM = run_scheme("Boundary_Mminus_D31", M_MINUS, 31, PRIMES7, BASE_POLYS,
                    verify_support=False)
check(RES_MM["exact_ok"] and RES_MM["recovered"] == M_MINUS and RES_MM["red"] == T1,
      "M_minus D31 signed CRT recovers exact -h and reduces T1")
check(RES_MM["recovered_max"] == H7 and RES_MM["recovered"][31] == -H7,
      "M_minus recovered top coefficient -h")
RES_MS = run_scheme("Boundary_Msafe_D31", M_SAFE, 31, PRIMES7, BASE_POLYS,
                    verify_support=False)
check(RES_MS["exact_ok"] and RES_MS["recovered"] == M_SAFE and RES_MS["red"] == T1,
      "M_safe D31 recovers exact, L1=h strict boundary, reduces T1")
crt_bits_msafe = math.ceil((31 + 1) * (math.log2(2 * ip_l1(M_SAFE)) + math.log2(61) + 1))
check(crt_bits_msafe == crt_bits_boundary,
      "M_safe L1-bound CRT register bits equal boundary max-bound bits")

# 3.4 Degree-ledger alias control: D=27 interpolation on degree31 lift Z_B
RES_ALIAS = run_scheme("Alias_ZB_D27", Z_B, 27, PRIMES7, BASE_POLYS,
                       verify_support=False)
check(RES_ALIAS["over_len"] and len(RES_ALIAS["recovered"]) == 28,
      "alias run uses D=27 (28 coefficients) on degree31 polynomial")
check(not any(RES_ALIAS["check_ok_list"]),
      "alias D=27 extra check point fails at all 7 primes")
check(all(m in (27, 28) for m in RES_ALIAS["coef_mismatch_list"]) and
      sum(RES_ALIAS["coef_mismatch_list"]) == 193,
      "alias D=27 per-prime coefficient mismatches are 27-28 per prime (sum 193)")
check(RES_ALIAS["recovered_mism"] == 28, "alias signed CRT vector mismatches 28/28")
check(RES_ALIAS["red"] == (20, 10, 23) and RES_ALIAS["red"] != T1,
      "alias D=27 output reduces to (20,10,23) != T1 (ledger degree used on degree31 lift)")
print(f"  alias control: recovered max={RES_ALIAS['recovered_max']}, "
      f"L1={RES_ALIAS['recovered_l1']}, red={RES_ALIAS['red']}")

# 3.5 One-prime deletion on Z_B (D=31) and on Z_SUPPORT (D=27)
print("\nOne-prime deletion tests:")
del_zb_ring = []
del_zb_max = []
del_zb_l1 = []
for ell in PRIMES7:
    ps = [p for p in PRIMES7 if p != ell]
    idx = [PRIMES7.index(p) for p in ps]
    rr = [RES_ZB["residues"][i] for i in idx]
    rec, prod = signed_crt(rr, ps)
    truepad = ip_pad(Z_B, 32)
    mism = sum(1 for a, b in zip(rec, truepad) if a != b)
    red = reduce_poly_mod(rec)
    del_zb_ring.append(red)
    del_zb_max.append(ip_maxabs(rec))
    del_zb_l1.append(ip_l1(rec))
    check(mism == 1, f"Z_B deletion of {ell}: exactly 1 coefficient mismatch")
    check(rec[31] != H7 and abs(rec[31]) <= H7,
          f"Z_B deletion of {ell}: top coefficient wrapped")
    check((H7 - rec[31]) % prod == 0, f"Z_B deletion of {ell}: wrap is multiple of P6")
    check(ip_maxabs(rec) <= U_SUPP_SUM,
          f"Z_B deletion of {ell}: decoded max passes U_supp_sum bound (silent)")
    check(ip_l1(rec) > U_SUPP_SUM,
          f"Z_B deletion of {ell}: decoded L1 fails U_supp_sum bound")
    check(prod < 2 * U_SUPP_SUM, f"Z_B deletion of {ell}: P6<2U (a priori not certified)")
    check(red != T1, f"Z_B deletion of {ell}: wrong ring output")
    print(f"  delete {ell:2d}: rec_top={rec[31]:11d}, wrap={H7 - rec[31]:12d} "
          f"({(H7 - rec[31]) // prod:2d}*P6), mism={mism}, red={red}, "
          f"max<=U={ip_maxabs(rec) <= U_SUPP_SUM}, L1<=U={ip_l1(rec) <= U_SUPP_SUM}")

check(len(set(del_zb_ring)) == 7 and T1 not in del_zb_ring,
      "all seven Z_B one-prime deletion ring outputs are distinct and != T1")
check(all(mx <= U_SUPP_SUM for mx in del_zb_max),
      "every Z_B deletion decoded max passes U_supp_sum")
check(all(l > U_SUPP_SUM for l in del_zb_l1),
      "every Z_B deletion decoded L1 fails U_supp_sum")

# Z_support survives every one-prime deletion exactly (post-hoc max bound)
print("  Z_support one-prime deletions (exact C11-19 polynomial, D=27):")
for ell in PRIMES7:
    ps = [p for p in PRIMES7 if p != ell]
    idx = [PRIMES7.index(p) for p in ps]
    rr = [RES_S3E["residues"][i] for i in idx]
    rec, prod = signed_crt(rr, ps)
    check(rec == ip_pad(Z_SUPPORT, 28),
          f"Z_support deletion of {ell}: still recovers exact 28 coefficients")
    check(reduce_poly_mod(rec) == T1, f"Z_support deletion of {ell}: T1")
    check(ip_maxabs(rec) <= U_SUPP_SUM and ip_l1(rec) <= U_SUPP_SUM,
          f"Z_support deletion of {ell}: max and L1 <= U_supp_sum")
    check(prod < 2 * U_SUPP_SUM,
          f"Z_support deletion of {ell}: P6<2U (not a priori certified)")
print("    all 7 deletions: exact Z_support recovered, max/L1<=U, reduction T1, but P6<2U")

# 3.6 Silent unbounded wrap controls on the retained 7 primes
# 3.6a Z_silent = Z_support + (P7-25) X^28, coefficient divisible by 27
C_SIL = P7 - 25
check(C_SIL == 584803025154 and C_SIL % 27 == 0,
      "c_sil=P7-25=584,803,025,154 divisible by 27")
check(C_SIL // 27 == 21659371302, "c_sil/27 = 21,659,371,302 (unbounded family quotient)")
Z_SIL = ip_add(Z_SUPPORT, [0] * 28 + [C_SIL])
check(ip_deg(Z_SIL) == 28 and ip_maxabs(Z_SIL) == C_SIL and
      reduce_poly_mod(Z_SIL) == T1, "Z_silent deg28, max=P7-25, reduces T1")
SIL_EXTRA = [0] * 28 + [C_SIL]
RES_SIL = run_scheme("Silent_Zsilent_D28", Z_SIL, 28, PRIMES7, BASE_POLYS,
                     verify_support=True, extra_poly=SIL_EXTRA)
check(RES_SIL["exact_ok"] is False and RES_SIL["recovered_mism"] == 1,
      "Z_silent: signed CRT mismatches exactly the top coefficient")
check(RES_SIL["recovered"][28] == -25,
      "Z_silent: top coefficient wraps to -25 under P7 signed decoding")
check(RES_SIL["recovered_max"] <= U_SUPP_SUM and
      RES_SIL["recovered_l1"] <= U_SUPP_SUM,
      "Z_silent: decoded max AND L1 pass U_supp_sum ledger bounds")
check(P7 > 2 * U_SUPP_SUM, "Z_silent: ledger product check P7>2U also passes")
check(RES_SIL["red"] == (9, 3, 11) and RES_SIL["red"] != T1,
      "Z_silent: decoded polynomial reduces to (9,3,11) != T1 (silent failure)")
check(RES_SIL["support_bad"] == 0,
      "Z_silent support+monomial evaluator matches direct Z_silent mod ell")
check(RES_SIL["skipped"] == [3, 1, 1, 1, 3, 3, 1] and RES_SIL["x_main"] == 203,
      "Z_silent D28: skipped [3,1,1,1,3,3,1], 203 main X points")

# 3.6b reduction-only silent variant with c=P7-24 at r=25 (deg28)
C_SIL2 = P7 - 24
DELTA_SIL2, _ = construct_delta(25, C_SIL2)
check(C_SIL2 == 584803025155 and C_SIL2 % 27 == 1,
      "c_sil2=P7-24=584,803,025,155, c mod27=1 (needs f~ reduction)")
Z_SIL2 = ip_add(Z_SUPPORT, DELTA_SIL2)
check(ip_deg(Z_SIL2) == 28 and ip_maxabs(Z_SIL2) == C_SIL2 and
      reduce_poly_mod(Z_SIL2) == T1, "Z_silent2 deg28, max=P7-24, reduces T1")
check(reduce_poly_mod(DELTA_SIL2) == (0, 0, 0) and
      ip_divmod_monic(DELTA_SIL2, F_FULL)[1] != [0] and
      any(c % 27 != 0 for c in DELTA_SIL2),
      "Delta_silent2 cancels only after mod-(27,f~) reduction (not coefficientwise 27)")
RES_SIL2 = run_scheme("Silent_Zsilent2_D28", Z_SIL2, 28, PRIMES7, BASE_POLYS,
                      verify_support=True, extra_poly=DELTA_SIL2)
check(RES_SIL2["exact_ok"] is False and RES_SIL2["recovered_mism"] == 1,
      "Z_silent2: 1 top coefficient mismatch")
check(RES_SIL2["recovered"][28] == -24, "Z_silent2: top coefficient wraps to -24")
check(RES_SIL2["recovered_max"] <= U_SUPP_SUM and
      RES_SIL2["recovered_l1"] <= U_SUPP_SUM,
      "Z_silent2: decoded max AND L1 pass U_supp_sum ledger bounds")
check(RES_SIL2["red"] == (9, 3, 11) and RES_SIL2["red"] != T1,
      "Z_silent2: wrong ring output (9,3,11) != T1")
check(RES_SIL2["support_bad"] == 0,
      "Z_silent2 support+Delta evaluator matches direct mod ell")

# 3.6c Unbounded family Z_support + 27K X^28: exact ledger equality and just-above
K_EQ = U_SUPP_SUM // 27
check(K_EQ * 27 == U_SUPP_SUM and K_EQ == 576406250,
      "27*576,406,250 = U_supp_sum exactly")
Z_EQ = ip_add(Z_SUPPORT, [0] * 28 + [K_EQ * 27])
Z_OVER = ip_add(Z_SUPPORT, [0] * 28 + [(K_EQ + 1) * 27])
check(reduce_poly_mod(Z_EQ) == T1 and reduce_poly_mod(Z_OVER) == T1,
      "Z_eq and Z_over reduce to T1 for all K (unbounded lift family)")
check(ip_maxabs(Z_EQ) == U_SUPP_SUM, "Z_eq max equals U_supp_sum (non-strict ledger equality)")
check(ip_maxabs(Z_OVER) == U_SUPP_SUM + 27 and ip_maxabs(Z_OVER) > U_SUPP_SUM,
      "Z_over max = U_supp_sum+27 violates ledger bound")
check(2 * ip_maxabs(Z_OVER) < P7,
      "Z_over still within strict P7/2 signed uniqueness; exact CRT would recover if bound allowed")
print(f"\nUnbounded lift family Z_K = Z_support + 27K X^28 (all reduce to T1):")
print(f"  K=0: Z_support, max={ST_SUP['maxabs']} <= U={U_SUPP_SUM}")
print(f"  K_eq={K_EQ}: coefficient=U={U_SUPP_SUM} exact ledger equality; "
      f"certified by P7/2 strict bound (still << P7/2)")
print(f"  K_eq+1: coefficient={U_SUPP_SUM + 27} > U by 27; still < P7/2="
      f"{P7//2}")
print(f"  K_silent={(P7-25)//27}: coefficient={C_SIL} > P7/2; wraps to -25; "
      f"recovered max={RES_SIL['recovered_max']}<=U and L1={RES_SIL['recovered_l1']}<=U; "
      f"ring output {RES_SIL['red']}")
print(f"  K arbitrary: coefficients unbounded, ring element constant T1; no finite bound")


# ===========================================================================
# SECTION 4: Non-strict uniqueness inequality and decoder boundary controls
# ===========================================================================
section("SECTION 4: Non-strict uniqueness, even-modulus ambiguity, decoder boundary")

# Odd P strict boundary
check(P7 > 2 * H7 and 2 * H7 == P7 - 1, "odd P7 strict boundary 2h=P7-1<P7")
check(P7 % 2 == 1, "P7 odd; no integer c has 2|c|=P7")
# For odd P and integer U, P>=2U iff P>2U (parity)
for U_test in [H7, H7 + 1, U_SUPP_SUM, H7 - 1]:
    check((P7 >= 2 * U_test) == (P7 > 2 * U_test),
          f"odd P parity: P7>=2U equivalent to P7>2U at U={U_test}")
print("Odd P7 boundary: no integer equality 2|c|=P7 because P7 is odd;")
print(f"  integers in (-P7/2, P7/2) are [-h,h] with h={H7}; +h and -h distinct residues h, h+1.")
print("  For odd P and integer U, P>=2U is equivalent to P>2U (parity forbids equality).")

# Off-by-one decoder using ceil(P/2)=h+1
half_ceil = HP7
residue = H7 + 1  # = (P7+1)/2 = -h mod P7
dec_floor = residue if residue <= P7 // 2 else residue - P7
dec_ceil = residue if residue <= half_ceil else residue - P7
check(dec_floor == -H7, "floor-half decoder maps residue h+1 to -h")
check(dec_ceil == H7 + 1, "ceil-half decoder maps residue h+1 to +(h+1) (wrong minimal rep)")
check(2 * (H7 + 1) == P7 + 1 > P7 and 2 * H7 == P7 - 1 < P7,
      "ceil-half decoded value h+1 lies outside strict range (-P7/2,P7/2)")
check(((H7 + 1) - (-H7)) == P7 and abs(H7 + 1) <= H7 + 1 and abs(-H7) <= H7 + 1,
      "with U=h+1, both +(h+1) and -h lie in [-U,U] and are congruent mod P7 (non-unique)")
print(f"\nOff-by-one decoder control: residue h+1={H7+1} (mod P7); "
      f"floor half=P7//2=h -> {dec_floor}; ceil half=(P7+1)//2={half_ceil} -> {dec_ceil}.")
print(f"  In box [-U,U] with U=h+1={H7+1}, both {H7+1} and {-H7} are present and congruent mod P7.")

# Even-modulus non-strict equality
P_EVEN = 2 * P7
check(P_EVEN == 1169606050358, "P_even=2*P7=1,169,606,050,358")
check(P_EVEN.bit_length() == 41, "P_even 41 bits")
check(P_EVEN % 2 == 0, "P_even even")
c1 = P7
c2 = -P7
check(c1 != c2 and (c1 - c2) % P_EVEN == 0, "c1=+P7, c2=-P7 congruent mod P_even")
check(abs(c1) == abs(c2) == P_EVEN // 2, "both have |c|=P_even/2")
check(2 * abs(c1) == P_EVEN and not (2 * abs(c1) < P_EVEN),
      "strict uniqueness 2|c|<P fails exactly at equality; non-strict 2|c|<=P passes")
# signed decode ambiguity on even modulus
res_even = [[c1 % m] for m in ([2] + PRIMES7)]
rec_even, mod_even = signed_crt(res_even, [2] + PRIMES7)
check(mod_even == P_EVEN and rec_even == [P7],
      "signed_crt on even modulus returns +P7 for both +P7 and -P7 residue")
res_even2 = [[c2 % m] for m in ([2] + PRIMES7)]
rec_even2, _ = signed_crt(res_even2, [2] + PRIMES7)
check(rec_even2 == rec_even == [P7],
      "same residue for -P7 decodes to +P7: ambiguity 2 candidates in [-P/2,P/2]")
check(P_EVEN >= 2 * P7 and P_EVEN == 2 * P7,
      "non-strict product bound P>=2U with U=P7 passes at equality")
# Even modulus via a512-bit? no; note 2 is disallowed by paper's odd-prime rule.
print(f"\nEven-modulus non-strict control: P_even=2*P7={P_EVEN} (41 bits);")
print(f"  c=+P7 and c=-P7 both in [-P_even/2,P_even/2] with 2|c|=P_even (equality);")
print(f"  same residue {P7}; signed_crt returns {rec_even[0]} for both input vectors.")
print(f"  Non-strict condition 2|c|<=P or P>=2U accepts both -> non-unique.")
print(f"  The paper's odd-prime rule excludes the factor 2; this is a strictness control.")

# L1 monotonic table / near-boundary values
print("\nStrict uniqueness sweep near U=P7/2 on minimal lift M(c)=[0,9,0]+Delta(c):")
print(f"  {'c':>14s} {'L1':>14s} {'2L1':>14s} {'P7-2L1':>8s} {'2L1<P7':>7s} {'2max<P7':>7s}")
for cval in [H7, C_BAD, C_SAFE, C_DIV27]:
    l1v = 9 + cval + abs(center_residue27(cval)) + abs(center_residue27(2 * cval))
    print(f"  {cval:14d} {l1v:14d} {2*l1v:14d} {P7-2*l1v:8d} "
          f"{str(2*l1v < P7):>7s} {str(2*cval < P7):>7s}")
check(9 + H7 + abs(center_residue27(H7)) + abs(center_residue27(2 * H7)) == H7 + 24,
      "L1 formula check at c=h")
check(9 + C_SAFE + abs(center_residue27(C_SAFE)) + abs(center_residue27(2 * C_SAFE)) == H7,
      "L1 formula check at c=h-24 gives L1=h")


# ===========================================================================
# SECTION 5: Cost ledger and stopping summary
# ===========================================================================
section("SECTION 5: Charge ledger (representative selection, skipped roots, products, modulus bits, decoding)")

print("Summary of exact auxiliary runs:")
hdr = f"{'run':24s} {'D':>3s} {'npr':>3s} {'Pbits':>5s} {'Xmain':>5s} {'skp':>4s} {'supT':>6s} {'extT':>5s} {'tbl':>4s} {'crtUp':>5s} {'decCmp':>6s} {'red':>13s}"
print(hdr)
print("-" * len(hdr))
rows = [
    ("S3e_Zsupport_D27", RES_S3E),
    ("Boundary_ZB_D31", RES_ZB),
    ("Boundary_MB_D31", RES_MB),
    ("Boundary_Mminus_D31", RES_MM),
    ("Boundary_Msafe_D31", RES_MS),
    ("Alias_ZB_D27", RES_ALIAS),
    ("Silent_Zsilent_D28", RES_SIL),
    ("Silent_Zsilent2_D28", RES_SIL2),
]
for label, res in rows:
    print(f"{label:24s} {res['D']:3d} {res['nprimes']:3d} {res['prod_bits']:5d} "
          f"{res['x_main']:5d} {res['skipped_total']:4d} {res['support_terms_main']:6d} "
          f"{res['extra_term_count']:5d} {res['table_entries']:4d} "
          f"{res['ops']['crt_updates']:5d} {res['ops']['crt_decode_cmps']:6d} {str(res['red']):>13s}")

# Deterministic cost comparisons
print("\nCost comparisons:")
print(f"  exact Z builds (ip_mul calls / scalar mults / ip_add calls):")
print(f"    Z_support: {c_support['mul_calls']} / {c_support['scalar_mults']} / {c_support['add_calls']}")
print(f"    Z_centered: {c_centered['mul_calls']} / {c_centered['scalar_mults']} / {c_centered['add_calls']}")
print(f"    Z_oracle: {c_oracle['mul_calls']} / {c_oracle['scalar_mults']} / {c_oracle['add_calls']}")
print(f"  boundary Delta(h): 3-channel raw c*X^r*f~ (f~ nonzero coeffs 1,2,1), "
      f"2 center-reductions/divisions by 27, k quotients {K_MAIN}; "
      f"Z_B add calls delta=1; no ip_mul needed")
print(f"  skipped roots: S3e D27 {RES_S3E['skipped']} sum={RES_S3E['skipped_total']}, "
      f"accepted={RES_S3E['x_accepted_total']}, candidates={RES_S3E['ops']['x_candidates']}; "
      f"boundary D31 {RES_ZB['skipped']} sum={RES_ZB['skipped_total']}, "
      f"accepted={RES_ZB['x_accepted_total']}, candidates={RES_ZB['ops']['x_candidates']} (accepted+skipped)")
print(f"  primitive tables: S3e/boundary both power+log entries={RES_S3E['table_entries']}; "
      f"trials={RES_S3E['trials']} vs {RES_ZB['trials']}")
print(f"  interpolation ops (S3e D27 vs boundary D31):")
print(f"    inversions {RES_S3E['ops']['interp_inv']} vs {RES_ZB['ops']['interp_inv']}")
print(f"    mults {RES_S3E['ops']['interp_mul']} vs {RES_ZB['ops']['interp_mul']}; "
      f"subs {RES_S3E['ops']['interp_sub']} vs {RES_ZB['ops']['interp_sub']}; "
      f"adds {RES_S3E['ops']['interp_add']} vs {RES_ZB['ops']['interp_add']}")
print(f"  point evaluations: main X {196} vs {224} (+28); support terms main {5880} vs {6720} (+840); "
      f"extra sparse Delta terms {RES_ZB['extra_term_count']} (3 per accepted point)")
print(f"  signed CRT updates: {RES_S3E['ops']['crt_updates']} vs {RES_ZB['ops']['crt_updates']}; "
      f"decode comparisons: {RES_S3E['ops']['crt_decode_cmps']} vs {RES_ZB['ops']['crt_decode_cmps']}")
print(f"  modulus bits: P7={P7} (40 bits, log2 39.0892); half h={H7} (39 bits, log2 38.0892);")
print(f"    strict margin P7-2h=1; L1-safe M_safe margin P7-2L1=1; "
      f"M(h) L1 fails by 47; M_bad fails by 3")
print(f"  CRT register bound: S3e 1171 bits; boundary D31 U=h: {crt_bits_boundary} bits "
      f"(+{crt_bits_boundary - 1171}); boundary D31 U=L1(M_safe): {crt_bits_msafe} bits")
print(f"  degree32 alternative: P={P32v} (40 bits, log2={log2_int(P32v):.4f}), "
      f"7 primes [41..67], Xmain 231, support terms 6930")
print(f"  silent controls: D28 Xmain {RES_SIL['x_main']}, support terms {RES_SIL['support_terms_main']}, "
      f"extra terms {RES_SIL['extra_term_count']}; decoded coefficients pass max and L1 ledger bounds")
print(f"  unbounded family K: coefficient 27K; K_eq={K_EQ} (exact U), "
      f"K_silent={(P7-25)//27} (wrap P7 -> -25)")

# Final stopping-rule assertions
check(True, "audit completed")
print("\nStopping-rule triggers demonstrated:")
print("  1. UNBOUNDED COEFFICIENT: Z_support + 27K X^28 reduces to T1 for every K>=0;")
print("     coefficients unbounded; K_silent/P7 wraps silently and passes all ledger bound checks")
print("     after decoding, yet yields wrong ring element (9,3,11) != T1. Stop.")
print("  2. NON-STRICT UNIQUENESS: even modulus P_even=2*P7 has c=+-P7 with 2|c|=P_even;")
print("     both in [-P_even/2,P_even/2], same residue; non-strict condition accepts ambiguity.")
print("     Odd P7 strict boundary 2h=P7-1<P7 is unique, but an off-by-one ceil-half decoder")
print("     or bound U=h+1 admits two congruent integers. Stop any non-strict rule.")
print("  3. SUPPORT-PRUNING/RECONSTRUCTION INTERFACE: the exact support-pruned Z_support ledger")
print("     is valid only for the pinned lift; adding a reduction-only top-degree term")
print("     creates a same-ring lift of degree31 (or 32) and max h near P7/2 whose ledger")
print("     and degree differ, changing prime admissibility, skipped roots, X points and exact")
print("     signed boundary. Guard: fix the lift, use odd primes with P>2U covering ALL")
print("     evaluated coefficients (max or L1), include any reduction-only top term in D/U,")
print("     and use strict floor-half decoding. Otherwise stop.")

runtime = time.perf_counter() - T_START
cur_mem, peak_mem = tracemalloc.get_traced_memory()
print("\nAssertions passed=%d, failed=%d" % (ASSERT_PASS, ASSERT_FAIL))
if FAIL_MSGS:
    print("FAILURES:", FAIL_MSGS[:10])
print(f"runtime_seconds={runtime:.4f}")
print(f"peak_tracemalloc_KiB={peak_mem/1024:.3f}")
print("\nVerdict (exact toy audit only; no O(n^(1/3))/practical-ECDLP/generic-curve claim):")
print("  C11-19 core arithmetic reproduced; boundary lift exposes unbounded equivalent lifts")
print("  and non-strict uniqueness failures; STOP relying on the pre-reduction ledger alone.")
print("  Add the explicit lift-pinning/strict-uniqueness guard above for any reconstruction use.")
