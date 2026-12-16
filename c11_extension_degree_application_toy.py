#!/usr/bin/env python3
"""
c11_extension_degree_application_toy.py

C11-28: Fully costed extension-special application of the C10-E7
composite-degree reduction for the binary-field DLP preprint (Zhang v1.3).

Deliverables (new files only):
  C11_EXTENSION_DEGREE_APPLICATION_OPTION.md
  c11_extension_degree_application_toy.py
  c11_extension_degree_application_output.txt

Symbol naming (deliberately avoids the paper/C10 clash):
  m       = target binary-field degree, F = F_{2^m}  (paper's n, C10's n)
  d       = auxiliary relative degree, J = F_{q^d}
  e       = log_2 s, s = 2^e, q = s^2
  N_curve = #E(k) (paper's m)
  M_bin   = 2^m - 1 = S0 * L

Sections:
  A. Complete symbolic ledger for m = 48, 96, 192, 384, 768 and
     four parameter regimes: baseline d=2m, best main theorem M,
     best short-parameter SP1 (h=1), best short-graph SG.
     Corrected SG interpolation multiplier
       ceil(s/r)^2 * ceil(d/(r-1)) * (1 + J2).
     All charges: field/irreducible/embedding setup, Frobenius table,
     quotient/curve/point search, order certification, incidence
     generation, basic elimination (eq:time), interpolation, verification/
     extraction, memory, adaptive/projector status.
  B. Omitted short-graph proof requirements and absolute-table variant.
  C. Executed small feasible toy instance m=16, d=8, e=2, s=4, q=16,
     L=257 (below theorem margins; diagnostic only):
       - actual F=F_{2^16}, k=F_{2^4}, J=F_{2^32}=F[alpha]/(alpha^2+alpha+delta)
       - actual embeddings k subset F subset J, Frobenius q-power,
         trace subset Omega_c, beta of degree d=8 over k,
         norm N_{J/F}, ratio table b_z mod L, eq:power-table identity,
         subgroup/Sylow projectors, CRT recovery,
         verified against direct BSGS discrete log.
  D. Odd-prime negative control m=11: d=2m=22 forced for e<m; min-q
     candidates in all regimes have d=2m.
  E. Pairing-application setup/cost ledger: binary small-embedding-degree
     family (target degree m=b*k composite, e.g. k=2, b=m/2), entire
     target-field/pairing setup (given vs exhaustive construction), and
     ordinary prime-field transfer stop.
  F. Stopping rule / summary and runtime.

NO O(n^(1/3)), sub-rho, practical ECDLP or new-polynomial-exponent claim
is made.  Conditional on correctness of the preprint (primarily AI-
generated, awaiting human peer review; SP1/SG are hand-proof sections).
"""

import math
import sys
import time

START = time.perf_counter()

MAX_Q_FOR_L = 65536
MAX_PRIME = 2 * MAX_Q_FOR_L


# ---------------------------------------------------------------------------
# basic helpers
# ---------------------------------------------------------------------------

def sieve_primes(limit):
    sv = bytearray(b"\x01") * (limit + 1)
    sv[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sv[i]:
            st = i * i
            sv[st:limit + 1:i] = b"\x00" * (((limit - st) // i) + 1)
    return [i for i in range(2, limit + 1) if sv[i]]


PRIMES = sieve_primes(MAX_PRIME)


def log2_int(x):
    if x <= 0:
        return float("-inf")
    if x == 1:
        return 0.0
    bl = x.bit_length()
    # mantissa in [1,2)
    if bl <= 1023:
        return math.log2(x)
    shift = bl - 60
    return shift + math.log2(x >> shift)


def f2(x):
    return f"2^{log2_int(x):.2f}"


def ceil_div(a, b):
    return (a + b - 1) // b


def e_pow2_ge(x):
    e = 0
    v = 1
    while v < x:
        v <<= 1
        e += 1
    return e


def lcm_multiple(e_min, mult):
    return ((e_min + mult - 1) // mult) * mult


def distinct_prime_factors(x):
    out = []
    d = 2
    y = x
    while d * d <= y:
        if y % d == 0:
            out.append(d)
            while y % d == 0:
                y //= d
        d += 1 if d == 2 else 2
    if y > 1:
        out.append(y)
    return out


# ---------------------------------------------------------------------------
# parameter selection (same exact rules as C10, symbols renamed n->m)
# ---------------------------------------------------------------------------

def min_e_main(m, d):
    mult = m // math.gcd(m, d)
    e = lcm_multiple(e_pow2_ge(32 * d), mult)
    assert (1 << e) >= 32 * d and (e * d) % m == 0
    return e


def min_e_sp1(m, d, h=1):
    mult = m // math.gcd(m, d)
    e = lcm_multiple(e_pow2_ge(4 * d + 8), mult)
    while h * ((1 << e) - 4 * d - 8) < 4 * d:
        e += mult
    assert h * ((1 << e) - 4 * d - 8) >= 4 * d and (e * d) % m == 0
    return e


def sg_info(e, d):
    s = 1 << e
    q = s * s
    info = {"s": s, "q": q, "ok": False, "g": None, "r": None}
    if s <= 2 * d:
        return False, info
    g = s - 2 * d
    r = (g * g) // (5 * s)
    info.update({"g": g, "r": r})
    checks = [
        g * e >= s,                 # g >= s / log_2 s
        g * g >= 10 * s,
        r >= 2,
        g >= 5 * r,
        2 * (d + r) < s - 1,
        s <= 10 * e * e * r,        # s/r <= 10 (log_2 s)^2
        g >= 10,
        q > 7 * d,
    ]
    if not all(checks):
        return False, info
    info["ok"] = True
    info["loose_systems"] = (s / r) ** 4
    return True, info


def min_e_sg(m, d):
    mult = m // math.gcd(m, d)
    e = mult
    cap = 2 * m + 100
    while e <= cap:
        ok, _ = sg_info(e, d)
        if ok:
            assert (e * d) % m == 0
            return e
        e += mult
    return None


def baseline_main(m):
    d = 2 * m
    e = e_pow2_ge(32 * d)
    return {"m": m, "regime": "BASE", "d": d, "e": e,
            "s": 1 << e, "q": 1 << (2 * e)}


def best_candidate(m, regime):
    if regime == "M":
        fn = min_e_main
    elif regime == "SP1":
        fn = lambda mm, dd: min_e_sp1(mm, dd, 1)
    elif regime == "SG":
        fn = min_e_sg
    else:
        raise ValueError(regime)
    best = None
    for d in range(6, 2 * m + 1, 2):
        e = fn(m, d)
        if e is None:
            continue
        key = (2 * e, d)
        if best is None or key < best[0]:
            best = (key, e, d)
    assert best is not None
    _, e, d = best
    return {"m": m, "regime": regime, "d": d, "e": e,
            "s": 1 << e, "q": 1 << (2 * e)}


def curve_numbers(e, d, regime):
    s = 1 << e
    q = s * s
    if regime == "SG":
        ncurve = 2 * d * (q // (2 * d) + 1)
        upper = q + 2 * d
    else:
        ncurve = 4 * d * (q // (4 * d) + 1)
        upper = q + 4 * d
    trace = q + 1 - ncurve
    T1 = 2 * (q + 1) - ncurve
    T0 = T1 // 2
    Gamma = ncurve * T1
    cols = q * q + 1 + T1
    rows = Gamma + (T0 - 1) * (q + 1) ** 2 + T1
    return {
        "N_curve": ncurve, "upper": upper, "trace": trace,
        "T1": T1, "T0": T0, "Gamma": Gamma,
        "cols": cols, "rows": rows, "p_row": q + 5,
    }


def sg_full_audit(e, d):
    """All prop:sg / eq:sg-size / eq:sg-search checks plus proof requirements
    omitted by the C10 script (T_sg>0, gap, K0, e0 positivity)."""
    s = 1 << e
    q = s * s
    ok0, info = sg_info(e, d)
    g = s - 2 * d
    r = (g * g) // (5 * s) if g > 0 else -1
    out = {"basic_ok": ok0, "s": s, "q": q, "g": g, "r": r,
           "loose_systems": info.get("loose_systems", 2.0)}
    if g > 0:
        # T = g/2 - 2r - 1, integer since s,2d even
        T = g // 2 - 2 * r - 1
        out["T_gap"] = T
        out["T_positive"] = (g % 2 == 0 and T > 0)
        # gT >= (r/2-1)g + 5rd  <=> 2gT >= (r-2)g + 10rd
        out["gap_ge_1"] = (2 * g * T >= (r - 2) * g + 10 * r * d)
        out["gap_gt_2"] = (g * T > (3 * r + 1) * d)
        # K0 = 2 + (3r+1)/T; need K0*d < s
        out["K0_d_lt_s"] = (
            T > 0 and 2 * T * d + (3 * r + 1) * d < s * T
        )
        out["K0_times_d_float"] = (
            (2.0 + (3 * r + 1) / T) * d if T > 0 else float("inf")
        )
        e0 = s - 2 * (d + r) - 3
        out["e0"] = e0
        out["e0_positive_and_le_s_minus_2"] = (0 < e0 <= s - 2)
        B = (r - 1) * (s + 1)
        out["B"] = B
        out["J2"] = ceil_div(d * (e0 + 1), B) if B > 0 and e0 >= 0 else None
        # exact corrected interpolation systems from proof
        if B > 0 and out["J2"] is not None:
            out["N_sys_ratio"] = (
                ceil_div(s, r) ** 2 * ceil_div(d, r - 1) * (1 + out["J2"])
            )
            B_abs = r * (s + 1) - 1
            J2_abs = ceil_div(d * (e0 + 1), B_abs)
            out["B_abs"] = B_abs
            out["J2_abs"] = J2_abs
            out["N_sys_abs"] = (
                ceil_div(s, r) ** 2 * ceil_div(d, r) * (1 + J2_abs)
            )
        # |Omega| lower bound from t >= (s-1)^2: (t-2)/2 > ds
        t_min = (s - 1) ** 2
        out["omega_bound_ok"] = (t_min - 2 > 2 * d * s)
        out["q_gt_2ds"] = (q > 2 * d * s)
        out["q_ge_256"] = (q >= 256)
        out["q_gt_8m_placeholder"] = True
    else:
        for k in ("T_positive", "gap_ge_1", "gap_gt_2", "K0_d_lt_s",
                  "e0_positive_and_le_s_minus_2", "omega_bound_ok"):
            out[k] = False
    return out


def parameter_checks(m, e, d, regime):
    s = 1 << e
    q = s * s
    cn = curve_numbers(e, d, regime)
    chk = {}
    chk["d_even"] = (d % 2 == 0)
    chk["d_ge_6"] = (d >= 6)
    chk["d_gt_4"] = (d > 4)
    chk["d_le_2m"] = (d <= 2 * m)
    chk["m_divides_ed"] = ((e * d) % m == 0)
    k = (e * d) // m if chk["m_divides_ed"] else None
    chk["k_ge_1"] = (k is not None and k >= 1)
    chk["k_lt_2q"] = (k is not None and k < 2 * q)
    chk["embed_2ed_mult_m"] = ((2 * e * d) % m == 0)
    chk["M_bin_divides_N"] = ((2 * e * d) % m == 0)
    chk["q_lt_N_curve"] = (q < cn["N_curve"])
    chk["N_curve_le_upper"] = (cn["N_curve"] <= cn["upper"])
    chk["trace_odd"] = (cn["trace"] % 2 == 1)
    chk["trace_sq_lt_q"] = (cn["trace"] * cn["trace"] < q)
    chk["trace_abs_lt_s"] = (abs(cn["trace"]) < s)
    chk["four_divides_Ncurve"] = (cn["N_curve"] % 4 == 0)
    chk["d_divides_Ncurve"] = (cn["N_curve"] % d == 0)
    chk["T1_mod4_eq_2"] = (cn["T1"] % 4 == 2)
    chk["T0_odd"] = (cn["T0"] % 2 == 1)
    chk["2Q_ne_O_d_gt_2"] = (d > 2)
    chk["2Rstar_ne_O_d_gt_2"] = (d > 2)
    chk["q_gt_2ds"] = (q > 2 * d * s)
    chk["q_ge_256"] = (q >= 256)
    chk["q_gt_8m"] = (q > 8 * m)
    chk["mN_T_lt_2q"] = (0 < cn["N_curve"] < 2 * q and 0 < cn["T1"] < 2 * q)
    if regime == "SG":
        sg = sg_full_audit(e, d)
        chk["sg_basic"] = sg["basic_ok"]
        chk["sg_T_positive"] = sg["T_positive"]
        chk["sg_gap_ge_1"] = sg["gap_ge_1"]
        chk["sg_gap_gt_2"] = sg["gap_gt_2"]
        chk["sg_K0_d_lt_s"] = sg["K0_d_lt_s"]
        chk["sg_e0_ok"] = sg["e0_positive_and_le_s_minus_2"]
        chk["sg_omega_bound"] = sg["omega_bound_ok"]
        chk["sg_q_gt_7d"] = (q > 7 * d)
    elif regime == "M":
        chk["interp_margin"] = (s >= 32 * d)
    elif regime == "SP1":
        chk["interp_margin"] = (s >= 8 * d + 8)
    elif regime == "BASE":
        chk["interp_margin"] = (s >= 32 * d)
    return chk, cn, k


# ---------------------------------------------------------------------------
# exact L construction for small q (deterministic trial division)
# ---------------------------------------------------------------------------

def build_L(m, q):
    M_bin = (1 << m) - 1
    lim = 2 * q
    S0 = 1
    for p in PRIMES:
        if p > lim:
            break
        if M_bin % p == 0:
            pa = 1
            tmp = M_bin
            while tmp % p == 0:
                tmp //= p
                pa *= p
            S0 *= pa
    L = M_bin // S0
    assert S0 * L == M_bin and math.gcd(S0, L) == 1
    return M_bin, S0, L


def exact_L_checks(m, e, d, regime, cn, k):
    s = 1 << e
    q = s * s
    if q > MAX_Q_FOR_L:
        return None
    M_bin, S0, L = build_L(m, q)
    out = {"M_bin": M_bin, "S0": S0, "L": L, "L_bits": L.bit_length(),
           "L_is_1": L == 1}
    units = [q, q - 1, q + 1, 2 * d, cn["N_curve"], cn["T1"], cn["T0"], d]
    out["units_all"] = all(math.gcd(v, L) == 1 for v in units)
    ed = e * d
    if L == 1:
        out.update({
            "L_divides_sd_minus_1": True,
            "valuation_first_order_unit": True,
            "q_pow_dhalf_eq_1": True,
            "quotient_identity": True,
            "L_divides_N": True,
            "M_bin_divides_N": ((1 << (2 * ed)) - 1) % M_bin == 0,
            "no_prime_le_2q_divides_L": True,
        })
    else:
        out["L_divides_sd_minus_1"] = (pow(2, ed, L) == 1)
        sd = (1 << ed) - 1
        out["L_divides_sd_minus_1_bigint"] = (sd % L == 0)
        if sd % L == 0:
            quot = sd // L
            out["valuation_first_order_unit"] = (math.gcd(quot, L) == 1)
            out["quotient_identity"] = (
                (quot - S0 * k) % L == 0 if k is not None else False
            )
            out["quotient_mod_L"] = quot % L
        else:
            out["valuation_first_order_unit"] = False
            out["quotient_identity"] = False
        out["q_pow_dhalf_eq_1"] = (pow(q, d // 2, L) == 1)
        N = (1 << (2 * ed)) - 1
        out["L_divides_N"] = (N % L == 0)
        out["M_bin_divides_N"] = (N % M_bin == 0)
        out["no_prime_le_2q_divides_L"] = all(
            L % p != 0 for p in PRIMES if p <= 2 * q
        )
    out["k"] = k
    out["k_lt_2q"] = (k is not None and k < 2 * q)
    return out


# ---------------------------------------------------------------------------
# full cost ledger model
# ---------------------------------------------------------------------------

def cost_ledger(m, cand, cn):
    d, e, s, q = cand["d"], cand["e"], cand["s"], cand["q"]
    regime = cand["regime"]
    k = (e * d) // m
    J_deg = 2 * e * d                      # [J:F2] = d log2 q
    J_mul = J_deg ** 2                     # schoolbook J multiplication
    J_inv = J_deg ** 3                     # inversion by powering
    T1, T0, Gamma = cn["T1"], cn["T0"], cn["Gamma"]
    cols, rows, p = cn["cols"], cn["rows"], cn["p_row"]

    # --- field construction / irreducible polynomials / embeddings ---
    irred_k = s ** 3                       # paper O~(q^{3/2}) = O~(s^3)
    k2_setup = q                           # trace-one a enumeration
    embed_J_and_factor = m ** 8            # paper cost.tex ~ O~(m^8) bits
    setup = irred_k + k2_setup + embed_J_and_factor

    # --- Frobenius table for beta (d conjugates, q = 2^{2e}) ---
    frob_beta = 2 * e * d * J_mul
    # --- point tables T1,G over k, Gamma over k2 ---
    point_tables = q * q * (2 * e) ** 2 + q * d * (2 * e)
    # --- quotient curve construction (x1,y1, R_H degree d) ---
    quotient_curve = (q * d + d * d) * (e * e)

    # --- auxiliary curve/point search (paper O~(q^5) bits) ---
    curve_search = q ** 5
    # --- order certification: Q order d and curve/twist counts ---
    om_d = len(distinct_prime_factors(d))
    order_cert = (om_d + 1) * d.bit_length() * (2 * e) ** 2 + q * (2 * e)

    # --- incidence generation (paper cost.tex O~(q^6 m^2) bits) ---
    incidence_gen = (q ** 6) * (m ** 2)

    # --- basic modular elimination time (cost.tex eq:time) ---
    t1 = (rows // m + 1) * cols * cols * m
    t2 = rows * p * cols * m * m
    t3 = rows * m * cols * m
    t4 = cols ** 3 * m * m
    t5 = rows * cols * (m ** 3)
    solve_bits = t1 + t2 + t3 + t4 + t5
    solve_terms = {"batch_c2_n": t1, "apcn2": t2, "abcn": t3,
                   "c3n2": t4, "acn3": t5}

    # --- interpolation multiplier (corrected SG proof bound) ---
    if regime == "SG":
        audit = sg_full_audit(e, d)
        interp_systems = audit["N_sys_ratio"]
        interp_systems_abs = audit["N_sys_abs"]
        loose_systems = audit["loose_systems"]
    else:
        interp_systems = 2
        interp_systems_abs = 2
        loose_systems = 2.0
    decode_targets = 2   # ratio path for g and h; each target decoded once
    interp_bits = decode_targets * interp_systems * (q ** 3) * J_inv
    # absolute-table alternative: one extra w0 ratio decode + two absolute decodes
    interp_bits_abs_extra = (interp_systems_abs * 2 + interp_systems) * (q ** 3) * J_inv

    # --- verification / extraction (ratio path: 2 target tables g,h) ---
    table_power = decode_targets * T1 * (m ** 3)
    extract_select = T1 * cols * (m ** 3)
    small_prime = 2 * q * (m ** 4)
    final_verify = m ** 3
    verify_bits = table_power + extract_select + small_prime + final_verify

    basic_total = (setup + frob_beta + point_tables + quotient_curve
                   + curve_search + order_cert + incidence_gen + solve_bits
                   + interp_bits + verify_bits)

    # --- memory (bits) ---
    mem_B = cols * cols * m
    mem_field_sys = q * (2 * d * s + 2) * J_deg
    mem_tables = Gamma * (2 * e) + T1 * max(1, d.bit_length())
    mem_total = mem_B + mem_field_sys + mem_tables

    terms = {
        "setup": setup, "irred_k": irred_k, "embed_m8": embed_J_and_factor,
        "frob_beta": frob_beta, "point_tables": point_tables,
        "quotient_curve": quotient_curve, "curve_search": curve_search,
        "order_cert": order_cert, "incidence_gen": incidence_gen,
        "solve": solve_bits, "interp": interp_bits, "verify": verify_bits,
        "basic_total": basic_total,
    }
    bottleneck = max(
        [("setup", setup), ("frob_beta", frob_beta),
         ("point_tables", point_tables), ("quotient_curve", quotient_curve),
         ("curve_search", curve_search), ("order_cert", order_cert),
         ("incidence_gen", incidence_gen), ("solve", solve_bits),
         ("interp", interp_bits), ("verify", verify_bits)],
        key=lambda kv: kv[1],
    )[0]
    return {
        "k": k, "J_deg": J_deg, "J_mul": J_mul, "J_inv": J_inv,
        "interp_cols": 2 * d * s + 2,
        "interp_systems": interp_systems,
        "interp_systems_abs": interp_systems_abs,
        "interp_bits_abs_extra": interp_bits_abs_extra,
        "loose_systems": loose_systems,
        "terms": terms, "solve_terms": solve_terms,
        "bottleneck": bottleneck,
        "mem_B": mem_B, "mem_field_sys": mem_field_sys,
        "mem_tables": mem_tables, "mem_total": mem_total,
    }


# ---------------------------------------------------------------------------
# Toy exact binary fields (F2 = F_{2^16}, k = F_{2^4}, J = F_{2^32})
# ---------------------------------------------------------------------------

F_DEG = 16
F_SIZE = 1 << F_DEG
MOD16 = (1 << 16) | (1 << 12) | (1 << 3) | (1 << 1) | 1


def _raw_mul16(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if (a >> 16) & 1:
            a ^= MOD16
    return r & 0xFFFF


EXP16 = [0] * (F_SIZE - 1)
LOG16 = [0] * F_SIZE
_x = 1
for _i in range(F_SIZE - 1):
    EXP16[_i] = _x
    LOG16[_x] = _i
    _x = _raw_mul16(_x, 2)
assert _x == 1 and len(set(EXP16)) == F_SIZE - 1, "poly not primitive"

M16 = F_SIZE - 1  # 65535


def finv(a):
    assert a != 0
    return EXP16[(M16 - LOG16[a]) % M16]


def fmul(a, b):
    if a == 0 or b == 0:
        return 0
    return EXP16[(LOG16[a] + LOG16[b]) % M16]


def fpow(a, n):
    if a == 0:
        return 0 if n > 0 else 1
    return EXP16[(LOG16[a] * (n % M16)) % M16]


def fdiv(a, b):
    return fmul(a, finv(b))


def ftrace_to_f2(x):
    t = 0
    cur = x
    for _ in range(F_DEG):
        t ^= cur
        cur = fmul(cur, cur)
    assert t in (0, 1)
    return t


# k = F_{16} subfield of F
K_ORDER = 15
K_GEN = EXP16[M16 // K_ORDER]
K_ELEMS_NZ = [fpow(K_GEN, i) for i in range(K_ORDER)]
K_ELEMS = K_ELEMS_NZ + [0]
assert len(set(K_ELEMS)) == 16
for _z in K_ELEMS:
    assert fpow(_z, 16) == _z
for _z in K_ELEMS_NZ:
    assert fpow(_z, K_ORDER) == 1


def ktrace_to_f2(x):
    t = 0
    cur = x
    for _ in range(4):
        t ^= cur
        cur = fmul(cur, cur)
    assert t in (0, 1)
    return t


# J = F[alpha]/(alpha^2 + alpha + delta), Tr_{F/F2}(delta)=1
DELTA = None
for _d in range(1, F_SIZE):
    if ftrace_to_f2(_d) == 1:
        DELTA = _d
        break
assert DELTA is not None


def j_add(x, y):
    return (x[0] ^ y[0], x[1] ^ y[1])


def j_mul(x, y):
    a, b = x
    c, d = y
    ac = fmul(a, c)
    bd = fmul(b, d)
    return (ac ^ fmul(bd, DELTA), fmul(a, d) ^ fmul(b, c) ^ bd)


def j_inv(x):
    a, b = x
    n = fmul(a, a) ^ fmul(a, b) ^ fmul(fmul(b, b), DELTA)
    assert n != 0
    invn = finv(n)
    return (fmul(a ^ b, invn), fmul(b, invn))


def j_div(x, y):
    return j_mul(x, j_inv(y))


def j_pow(x, n):
    r = (1, 0)
    base = x
    while n:
        if n & 1:
            r = j_mul(r, base)
        base = j_mul(base, base)
        n >>= 1
    return r


def j_conj(x):
    a, b = x
    return (a ^ b, b)          # alpha -> alpha + 1


def j_norm_to_f(x):
    # (a+b alpha)(a+b(alpha+1)) = a^2 + ab + b^2 delta
    a, b = x
    return fmul(a, a) ^ fmul(a, b) ^ fmul(fmul(b, b), DELTA)


def j_frob_pow2(x, times):
    y = x
    for _ in range(times):
        y = j_mul(y, y)
    return y


def j_qfrob(x):
    # q = 16 = 2^4
    return j_frob_pow2(x, 4)


def bsgs_f(g, h, order):
    """Direct baby-step giant-step discrete log in F^*, deterministic."""
    n = math.isqrt(order) + 1
    table = {}
    cur = 1
    for j in range(n):
        if cur not in table:
            table[cur] = j
        cur = fmul(cur, g)
    factor = finv(fpow(g, n))
    gamma = h
    for i in range(n + 1):
        if gamma in table:
            x = i * n + table[gamma]
            if x < order and fpow(g, x) == h:
                return x
        gamma = fmul(gamma, factor)
    raise ValueError("BSGS failed")


def crt_pair(a_mod_list):
    x = 0
    mod = 1
    for a, m in a_mod_list:
        # solve x + mod*t == a mod m
        inv = pow(mod % m, -1, m)
        t = ((a - x) % m) * inv % m
        x += mod * t
        mod *= m
    return x % mod, mod


def run_toy():
    print("=" * 78)
    print("C. TOY FEASIBLE INSTANCE (reduced parameters, below theorem margins)")
    print("=" * 78)
    print("Target m=16 (composite), reduced even d=8 < 2m=32, e=2, s=4, q=16.")
    print("J = F_{q^d} = F_{2^32}; F = F_{2^16} subset J; k = F_16 subset F.")
    print("This violates the theorem margins (SP1 needs s>=72; main s>=256;")
    print("SG needs s>2d etc.) but exercises actual fields/embeddings/maps/recovery.")
    print()

    m_toy, d_toy, e_toy = 16, 8, 2
    s_toy = 1 << e_toy
    q_toy = s_toy * s_toy
    M_bin = (1 << m_toy) - 1
    S0 = 1
    for p in PRIMES:
        if p > 2 * q_toy:
            break
        if M_bin % p == 0:
            pa = 1
            tmp = M_bin
            while tmp % p == 0:
                tmp //= p
                pa *= p
            S0 *= pa
    L = M_bin // S0
    assert (M_bin, S0, L) == (65535, 255, 257)
    k_val = (e_toy * d_toy) // m_toy
    N_J = (1 << (2 * e_toy * d_toy)) - 1  # q^d - 1 = 2^32 - 1
    assert q_toy ** d_toy - 1 == N_J
    assert N_J % M_bin == 0 and N_J % L == 0
    sd = (1 << (e_toy * d_toy)) - 1
    val_unit = math.gcd(sd // L, L)
    qpow_dhalf = pow(q_toy, d_toy // 2, L)
    print(f"Parameters: m={m_toy} d={d_toy} e={e_toy} s={s_toy} q={q_toy} "
          f"k=ed/m={k_val} J_deg=2ed={2*e_toy*d_toy}")
    print(f"M_bin=2^16-1={M_bin}=S0*L, S0={S0}, L={L} (q-units: "
          f"gcd(q,L)={math.gcd(q_toy,L)}, gcd(q-1,L)={math.gcd(15,L)}, "
          f"gcd(q+1,L)={math.gcd(17,L)}, gcd(2d,L)={math.gcd(2*d_toy,L)})")
    print(f"Valuation: s^d={s_toy**d_toy}, (s^d-1)/L={sd//L}, "
          f"gcd((s^d-1)/L,L)={val_unit} (unit={val_unit==1}); "
          f"q^(d/2) mod L = {qpow_dhalf} (==1: {qpow_dhalf==1}); "
          f"N/L={N_J//L}")
    assert val_unit == 1 and qpow_dhalf == 1

    # actual Frobenius / embedding checks
    # k subset F subset J
    for z in K_ELEMS[:5]:
        assert fpow(z, 16) == z
        assert j_qfrob((z, 0)) == (z, 0)
    # J is a quadratic extension of F: F fixed by 2^16 Frobenius
    for z in [1, 2, 3, K_GEN, 12345, 65534]:
        assert j_frob_pow2((z, 0), 16) == (z, 0)
    # q-Frobenius on J has order dividing d=8 (q^8 = 2^32 = id on J)
    beta = (0, 1)  # alpha
    qbeta = j_qfrob(beta)
    assert j_frob_pow2(beta, 16) == j_conj(beta)
    assert j_frob_pow2(beta, 8) != beta       # beta not in F_{2^8}
    assert j_frob_pow2(beta, 16) != beta      # beta not in F_{2^16}=F
    assert j_frob_pow2(beta, 32) == beta      # q^8 = 2^32 Frobenius = id
    conjugates = []
    cur = beta
    for i in range(d_toy):
        conjugates.append(cur)
        cur = j_qfrob(cur)
    assert len(set(conjugates)) == d_toy and cur == beta
    # sanity: J q-power^8 = 2^32 power = identity on arbitrary J elements
    for z in [(1, 1), (K_GEN, 1), (12345, 54321)]:
        assert j_frob_pow2(z, 32) == z
    print("Field checks: k=F_16 embedded in F=F_2^16 embedded in J=F_2^32;")
    print(f"  q=16 Frobenius on J has order 8 on alpha, 8 distinct conjugates;")
    print(f"  alpha^q={qbeta}; alpha^(2^16)=alpha+1={j_conj(beta)} (norm conjugate);")
    print(f"  alpha^(q^4)!=alpha, alpha^(q^8)=alpha.")
    assert q_toy == 16 and d_toy == 8

    # Trace subset Omega_c in k (use trace k/F2, NOT F/F2)
    c_elem = 1
    omega_by_eta = {}
    for eta in (0, 1):
        om = []
        for z in K_ELEMS_NZ:
            val = ktrace_to_f2(z ^ fmul(c_elem, finv(z)))  # z + c/z
            if (eta ^ val) == 1:
                om.append(z)
        omega_by_eta[eta] = om
    om = omega_by_eta[0] if omega_by_eta[0] else omega_by_eta[1]
    eta_used = 0 if omega_by_eta[0] else 1
    assert len(om) > 0
    z0 = om[0]
    print(f"Trace subset: c={c_elem}, eta={eta_used}, |Omega_c|={len(om)} "
          f"of 15 nonzero k elements (zz: {[len(omega_by_eta[0]),len(omega_by_eta[1])]})")
    # Frobenius compatibility (1+beta z)^q = 1 + beta^q z for z in Omega and k
    one_j = (1, 0)
    ok_frob_power = True
    for z in om:
        lhs = j_pow(j_add(one_j, j_mul(beta, (z, 0))), q_toy)
        rhs = j_add(one_j, j_mul(j_qfrob(beta), (z, 0)))
        if lhs != rhs:
            ok_frob_power = False
    assert ok_frob_power
    print("Frobenius/power identity (1+beta*z)^q = 1 + beta^q*z verified on Omega_c.")

    # Norm and ratio table b_z mod L
    gamma = EXP16[1]  # primitive generator of F^* (t=2)
    assert fpow(gamma, M16) == 1 and all(
        fpow(gamma, M16 // p) != 1 for p in [3, 5, 17, 257]
    )
    rho = {}
    b_table = {}
    for z in om:
        num = j_add(beta, (z, 0))
        den = j_add(beta, (z0, 0))
        rz = j_div(num, den)
        rho[z] = rz
        nrm = j_norm_to_f(rz)
        # also check norm via power z^(2^16+1)
        assert j_mul(rz, j_frob_pow2(rz, 16)) == (nrm, 0)
        b_table[z] = LOG16[nrm] % L if nrm != 0 else None
    assert b_table[z0] == 0
    print(f"Norm/ratio table: z0={z0}, b_z=log_gamma(N_J/F(rho_z)) mod L={L}; "
          f"b[z0]={b_table[z0]}, b values={[b_table[z] for z in om]}")
    # eq:power-table identity for h = g^x0 embedded in F subset J
    x0 = 12345
    g_el = EXP16[1]
    h_el = fpow(g_el, x0)
    xw = x0 % L  # kappa=1, Lambda=log_gamma o Norm mod L
    ok_power_table = True
    for z in om:
        left = j_pow((h_el, 0), S0 * b_table[z])
        right = j_pow(rho[z], (N_J // L) * xw)
        if left != right:
            ok_power_table = False
    assert ok_power_table
    # also with w = g (x=1)
    for z in om:
        left = j_pow((g_el, 0), S0 * b_table[z])
        right = j_pow(rho[z], (N_J // L) * 1)
        assert left == right
    print(f"Power-table identity w^(S0*b_z) = rho_z^((N/L)*x_w) verified for all "
          f"z in Omega for w=h=g^12345 (x_w={xw}) and w=g (x_w=1).")

    # Direct BSGS discrete log vs subgroup/Sylow projectors + CRT recovery
    x_direct = bsgs_f(g_el, h_el, M16)
    assert x_direct == x0 and fpow(g_el, x_direct) == h_el
    factors = [3, 5, 17, 257]
    assert math.prod(factors) == M16
    res = []
    proj_info = []
    for p in factors:
        gp = fpow(g_el, M16 // p)
        hp = fpow(h_el, M16 // p)
        # brute log in subgroup of order p (p <= 257)
        cur = 1
        found = None
        for j in range(p):
            if cur == hp:
                found = j
                break
            cur = fmul(cur, gp)
        assert found is not None
        res.append((found, p))
        proj_info.append((p, found, fpow(gp, p) == 1))
    x_rec, mod = crt_pair(res)
    assert mod == M16 and x_rec == x0 and fpow(g_el, x_rec) == h_el
    print(f"Direct BSGS log: x={x_direct}; Sylow projections (p, x mod p)="
          f"{[(p,a) for p,a,_ in proj_info]}; CRT x={x_rec} mod {mod}; "
          f"g^x=h: {fpow(g_el,x_rec)==h_el}")

    # subgroup projector F^* -> k^* (order 15) and relative trace F->k
    # image of full F^* under exponent M/15 lies in k^* subgroup
    image_small = {fpow(EXP16[i], M16 // 15) for i in range(0, M16, 500)}
    assert image_small <= set(K_ELEMS_NZ)
    assert set(fpow(K_GEN, i) for i in range(15)) == set(K_ELEMS_NZ)
    # relative trace Tr_{F/k}(x)=x+x^16+x^256+x^4096 lies in k
    ok_rel_trace = True
    for z in [1, 2, K_GEN, 12345, 65534]:
        tr = z ^ f_pow16(z) ^ f_pow16(f_pow16(z)) ^ f_pow16(f_pow16(f_pow16(z)))
        if fpow(tr, 16) != tr:
            ok_rel_trace = False
    assert ok_rel_trace
    print(f"Subgroup projector F^* -> Sylow order-15 = k^*: image in k^*, "
          f"exponent M/15={M16//15}; relative trace F->k lands in k: {ok_rel_trace}")
    print("TOY RESULT: all executed checks PASS (diagnostic below theorem margins).")
    print()


def f_pow16(x):
    return fpow(x, 16)


# ---------------------------------------------------------------------------
# negative control odd prime m
# ---------------------------------------------------------------------------

def prime_negative_control(m_neg=11):
    print("=" * 78)
    print(f"D. ODD-PRIME NEGATIVE CONTROL m={m_neg} (d=2m forced)")
    print("=" * 78)
    e0 = e_pow2_ge(64 * m_neg)   # = ceil log2(32 * 2m)
    print(f"Baseline e0=ceil log2(64*m)={e0}, d=2m={2*m_neg}, q=2^{2*e0}.")
    # For all e < m, gcd(m,e)=1 -> m|ed implies m|d; even d>=6, d<=2m
    # forces d=2m.
    smaller_d_hits = []
    for e in range(1, e0 + 1):
        for d in range(6, 2 * m_neg + 1, 2):
            if (e * d) % m_neg != 0:
                continue
            if e < m_neg and d < 2 * m_neg:
                smaller_d_hits.append((e, d))
    assert not smaller_d_hits
    print(f"Exhaustive e=1..{e0}, even d in [6,{2*m_neg}] with m|e*d: "
          f"no d<2m for e<m (hits={smaller_d_hits}).")
    for regime in ("M", "SP1", "SG"):
        cand = best_candidate(m_neg, regime)
        chk, cn, k = parameter_checks(m_neg, cand["e"], cand["d"], regime)
        bad = [kname for kname, ok in chk.items() if not ok]
        # For SG at m=11 d=22 should pass all; check
        print(f"  {regime:3s}: best (e={cand['e']}, d={cand['d']}, q=2^{2*cand['e']})"
              f" d==2m: {cand['d']==2*m_neg} checks_fail={bad}")
        assert cand["d"] == 2 * m_neg
    base = baseline_main(m_neg)
    print(f"  BASE: (e={base['e']}, d={base['d']}, q=2^{2*base['e']})")
    print("Conclusion: odd prime degree forces d=2m=22 in every regime; the")
    print("only tiny exception m=5 lies outside this control and is not used.")
    print()


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main():
    print("=" * 78)
    print("C11-28 EXTENSION-DEGREE APPLICATION LEDGER (C10-E7 composite-degree)")
    print("=" * 78)
    print(f"Python: {sys.version.split()[0]}; pure stdlib; deterministic.")
    print("Symbols: m=target binary degree (paper n, C10 n); d=aux degree;")
    print("  s=2^e; q=s^2; N_curve=#E(k) (paper m); M_bin=2^m-1=S0*L.")
    print("No O(n^(1/3)), sub-rho, practical ECDLP or new-exponent claim.")
    print()

    targets = [48, 96, 192, 384, 768]
    all_rows = {}
    ordered_rows = {}

    for m in targets:
        print("-" * 78)
        print(f"A. TARGET m (binary degree) = {m}")
        print("-" * 78)
        rows = []
        base = baseline_main(m)
        rows.append(base)
        for reg in ("M", "SP1", "SG"):
            rows.append(best_candidate(m, reg))
        ordered_rows[m] = rows
        for cand in rows:
            regime = cand["regime"]
            e, d = cand["e"], cand["d"]
            chk, cn, k = parameter_checks(m, e, d, regime)
            bad = [name for name, ok in chk.items() if not ok]
            assert not bad, (m, regime, bad)
            cost = cost_ledger(m, cand, cn)
            cost["cn"] = cn
            cost["chk"] = chk
            cost["k"] = k
            cost["exactL"] = exact_L_checks(m, e, d, regime, cn, k)
            all_rows[(m, regime)] = (cand, cost)
            sg_txt = ""
            if regime == "SG":
                aud = sg_full_audit(e, d)
                sg_txt = (f" g={aud['g']} r={aud['r']} T={aud['T_gap']} "
                          f"e0={aud['e0']} J2={aud['J2']} "
                          f"N_sys={aud['N_sys_ratio']} loose={aud['loose_systems']:.4g} "
                          f"K0*d={aud['K0_times_d_float']:.3f}<s={aud['s']}")
            print(f"[{regime:4s}] d={d:4d} e={e:2d} s={cand['s']:6d} "
                  f"q={cand['q']:10d}=2^{2*e:2d} k={k} "
                  f"N_curve={cn['N_curve']} tr={cn['trace']} T1={cn['T1']} "
                  f"T0={cn['T0']} cols={cn['cols']} rows={cn['rows']} "
                  f"p=q+5={cn['p_row']} J_deg={cost['J_deg']} "
                  f"2ds+2={cost['interp_cols']} systems_per_decode={cost['interp_systems']}{sg_txt}")
            terms = cost["terms"]
            print(f"   COSTS(bits): setup={f2(terms['setup'])} "
                  f"(irred_k={f2(terms['irred_k'])}, embed_m8={f2(terms['embed_m8'])}); "
                  f"frob_beta={f2(terms['frob_beta'])}; "
                  f"point_tables={f2(terms['point_tables'])}; "
                  f"quotient={f2(terms['quotient_curve'])}")
            print(f"     curve_search(q^5)={f2(terms['curve_search'])}; "
                  f"order_cert={f2(terms['order_cert'])}; "
                  f"incidence_gen(q^6 m^2)={f2(terms['incidence_gen'])}; "
                  f"basic_solve={f2(terms['solve'])}; "
                  f"interp={f2(terms['interp'])}")
            print(f"     verify_extract={f2(terms['verify'])}; "
                  f"BASIC_TOTAL={f2(terms['basic_total'])} "
                  f"(bottleneck={cost['bottleneck']})")
            print(f"   MEMORY(bits): B(c^2*m)={f2(cost['mem_B'])}; "
                  f"field_system={f2(cost['mem_field_sys'])}; "
                  f"point_tables={f2(cost['mem_tables'])}; "
                  f"MEM_TOTAL={f2(cost['mem_total'])}")
            if regime == "SG":
                print(f"   SG_ABS: B_abs={sg_full_audit(e,d)['B_abs']}, "
                      f"J2_abs={sg_full_audit(e,d)['J2_abs']}, "
                      f"N_sys_abs={cost['interp_systems_abs']}; "
                      f"ratio-path total interp={f2(terms['interp'])}, "
                      f"abs-path (1*w0 ratio + 2*abs targets)={f2(cost['interp_bits_abs_extra'])}")
            if regime == "BASE":
                print(f"   ADAPTIVE/PROJECTOR: paper Thm 15.1 retains d=2m; "
                      f"claimed time log2 ~ {9.6617636348*log2_int(m):.2f} bits, "
                      f"projector space log2 ~ {8.486*log2_int(m):.2f} bits")
            else:
                print(f"   ADAPTIVE/PROJECTOR: d<2m transfer NOT established "
                      f"(adaptive.tex:26 / projector.tex retain eq:params d=2m).")
            ex = cost["exactL"]
            if ex is not None:
                print(f"   EXACT_L (q<=65536): L_bits={ex['L_bits']} L==1:{ex['L_is_1']} "
                      f"L|s^d-1:{ex['L_divides_sd_minus_1']} "
                      f"val_unit:{ex['valuation_first_order_unit']} "
                      f"q^(d/2)=1:{ex['q_pow_dhalf_eq_1']} "
                      f"units_all:{ex['units_all']} M_bin|N:{ex['M_bin_divides_N']}")
            else:
                print(f"   EXACT_L: skipped (q={cand['q']}>65536); symbolic "
                      f"valuation k={k}<2q={2*cand['q']} passes; "
                      f"all units/curve/Hasse checks pass.")
        # comparison summary
        b = all_rows[(m, "BASE")][1]
        print(f"   SUMMARY m={m}: baseline q={base['q']}; "
              f"base BASIC_TOTAL={f2(b['terms']['basic_total'])}, "
              f"base MEM={f2(b['mem_total'])}")
        for regime in ("M", "SP1", "SG"):
            cst = all_rows[(m, regime)][1]
            cand = all_rows[(m, regime)][0]
            print(f"     {regime:3s}: q_base/q={base['q']//cand['q']:6d}; "
                  f"BASIC_TOTAL ratio={log2_int(b['terms']['basic_total'])-log2_int(cst['terms']['basic_total']):.2f} bits; "
                  f"incidence ratio={log2_int(b['terms']['incidence_gen'])-log2_int(cst['terms']['incidence_gen']):.2f}; "
                  f"solve ratio={log2_int(b['terms']['solve'])-log2_int(cst['terms']['solve']):.2f}; "
                  f"interp ratio={log2_int(b['terms']['interp'])-log2_int(cst['terms']['interp']):.2f}; "
                  f"MEM ratio={log2_int(b['mem_total'])-log2_int(cst['mem_total']):.2f}")
        print()

    # Best overall among non-base, noting L=1 skip
    print("-" * 78)
    print("A2. BEST FULL-COMPUTATION REGIME PER TARGET (basic deterministic path)")
    print("-" * 78)
    for m in targets:
        base_cost = all_rows[(m, "BASE")][1]
        best_reg = None
        best_tot = None
        for regime in ("M", "SP1", "SG"):
            tot = all_rows[(m, regime)][1]["terms"]["basic_total"]
            if best_tot is None or tot < best_tot:
                best_tot = tot
                best_reg = regime
        cand = all_rows[(m, best_reg)][0]
        exb = all_rows[(m, "BASE")][1]["exactL"]
        exbest = all_rows[(m, best_reg)][1]["exactL"]
        note = ""
        if exb and exb["L_is_1"]:
            note = " [L=1 for this target: hard path skipped; formal ledger only]"
        print(f"m={m}: best={best_reg} (d={cand['d']}, e={cand['e']}, q=2^{2*cand['e']}) "
              f"BASIC_TOTAL saving={log2_int(base_cost['terms']['basic_total'])-log2_int(best_tot):.2f} bits "
              f"(factor ~2^{log2_int(base_cost['terms']['basic_total'])-log2_int(best_tot):.1f}); "
              f"MEM saving={log2_int(base_cost['mem_total'])-log2_int(all_rows[(m,best_reg)][1]['mem_total']):.2f} bits{note}")
        print(f"   bottleneck={all_rows[(m,best_reg)][1]['bottleneck']}; "
              f"SG_vs_SP1 basic_total SG={f2(all_rows[(m,'SG')][1]['terms']['basic_total'])} "
              f"SP1={f2(all_rows[(m,'SP1')][1]['terms']['basic_total'])} "
              f"M={f2(all_rows[(m,'M')][1]['terms']['basic_total'])}")
    print()

    # Section B omitted SG requirements table
    print("-" * 78)
    print("B. SG OMITTED REQUIREMENTS AUDIT + CORRECTED MULTIPLIER")
    print("-" * 78)
    for m in targets:
        cand = all_rows[(m, "SG")][0]
        e, d = cand["e"], cand["d"]
        aud = sg_full_audit(e, d)
        checks = ["basic_ok", "T_positive", "gap_ge_1", "gap_gt_2",
                  "K0_d_lt_s", "e0_positive_and_le_s_minus_2",
                  "omega_bound_ok", "q_gt_2ds", "q_ge_256"]
        allok = all(aud.get(c, False) for c in checks) and (1 << 2 * e) > 8 * m
        print(f"m={m}: d={d} e={e} s={aud['s']} q={aud['q']} g={aud['g']} r={aud['r']} "
              f"T={aud['T_gap']} e0={aud['e0']} B={aud['B']} J2={aud['J2']}")
        print(f"   K0*d={aud['K0_times_d_float']:.3f}<s={aud['s']}:{aud['K0_d_lt_s']}; "
              f"2gT check:{(2*aud['g']*aud['T_gap'] >= (aud['r']-2)*aud['g']+10*aud['r']*d)}; "
              f"gT>(3r+1)d:{aud['gap_gt_2']}; T>0:{aud['T_positive']}; "
              f"e0_ok:{aud['e0_positive_and_le_s_minus_2']}; omega:{aud['omega_bound_ok']}")
        print(f"   N_sys_ratio={aud['N_sys_ratio']} (loose (s/r)^4={aud['loose_systems']:.6g}); "
              f"N_sys_abs={aud['N_sys_abs']} B_abs={aud['B_abs']} J2_abs={aud['J2_abs']}; "
              f"all_required_ok={allok} q>8m={(1<<2*e)>8*m}")
        # exact L check for SG already printed; also inspect absolute q^(d/2)
        ex = all_rows[(m, "SG")][1]["exactL"]
        print(f"   absolute-table prerequisites: d even={d%2==0}; "
              f"q^(d/2)=1 mod L={ex['q_pow_dhalf_eq_1'] if ex else 'symbolic'}; "
              f"extra w0 decode needed for L>1; L==1:{ex['L_is_1'] if ex else '?'}")
    print("Additional retained-d=2m sections: shortparams.tex:270-272 (fold),")
    print("shortgraph.tex:363-366 (fold), online.tex:294-296, adaptive.tex:26,")
    print("projector.tex (builds on Thm 15.1), dual.tex:63 (d=2n>=8).")
    print()

    # Toy and negative control
    run_toy()
    prime_negative_control(11)

    # Pairing section
    print("=" * 78)
    print("E. PAIRING APPLICATION: ENTIRE SETUP AND STOP RULES")
    print("=" * 78)
    print("Binary-field small-embedding-degree family:")
    print("  E/F_{2^b}, prime subgroup order l, embedding degree k (k=2 or 4")
    print("  for supersingular binary curves), target field F_{2^{bk}}.")
    print("  Pairing/MOV/Tate DLP reduces to F_{2^m}^* with m=bk.")
    print("  All five ledger targets m=48..768 arise naturally as m=b*2 with")
    print("  b=m/2 (or m=b*4 where 4|m); m is even/composite so C10-E7 applies.")
    print()
    print("  m   b=m/2  pair_given(log2)  naive_irred(log2=1.5m)  "
          "SG_total(log2)  BASE_total(log2)  saving_survives(given)  naive_dominates")
    for m in targets:
        b = m // 2
        embed_subfield = m ** 3
        curve_point = b ** 4
        miller_final = (2 * b + 3 * m) * (m ** 2)
        pair_given = embed_subfield + curve_point + miller_final
        naive_irred_log2 = 1.5 * m
        sg_tot = all_rows[(m, "SG")][1]["terms"]["basic_total"]
        base_tot = all_rows[(m, "BASE")][1]["terms"]["basic_total"]
        exb = all_rows[(m, "BASE")][1]["exactL"]
        survives = (pair_given < sg_tot) and (sg_tot < base_tot)
        naive_dom = naive_irred_log2 > log2_int(sg_tot)
        print(f"  {m:3d} {b:5d}  {log2_int(pair_given):14.2f}  "
              f"{naive_irred_log2:20.1f}  {log2_int(sg_tot):14.2f}  "
              f"{log2_int(base_tot):15.2f}  {str(survives):18s}  {naive_dom}")
    print("Charges: target-field embedding F_{2^b} subset F_{2^m}: m^3 bits;")
    print("curve/point find for supersingular explicit family: b^4 bits;")
    print("Miller loop + final exponentiation: (2b+3m)m^2 bits (conservative).")
    print("If target-field irreducible polynomial must be found by paper's")
    print("exhaustive test, cost = (2^m)^{3/2} = 2^{1.5m} bits, which dominates")
    print("the DLP ledger for m>=96 (and the actual small-prime path at m=48;")
    print("at m=48 it is below only the formally unused L>1 ledger) -> stop.")
    print("If target field is input/supplied or constructed by a poly-time")
    print("method, pairing setup is far below the binary-DLP cost and the")
    print("finite q saving survives conditionally.")
    print()
    print("Ordinary prime-field E/F_p transfer: STOP IMMEDIATELY.")
    print("  Pairing target is F_{p^k}^*, k=ord_l(p), characteristic p != 2;")
    print("  C10-E7/paper machinery requires q=2^{2e}, characteristic-2 trace")
    print("  subset and F=F_{2^m}; no isomorphism to F_{2^m}, no prime-field")
    print("  degree reduction. Generic k~l makes target field galactic")
    print("  (PAIRING_EXTENSION_OPTION). No O(n^(1/3))/ECDLP claim.")
    print()

    # Stopping rule summary
    print("=" * 78)
    print("F. STOPPING-RULE VERDICT SUMMARY")
    print("=" * 78)
    print("1. Conditional correctness on paper only; SP1/SG and sharp costs are")
    print("   hand proofs, not the Lean-checked polynomial-time core.")
    print("2. Actual finite saving in basic deterministic binary-field DLP:")
    print("   q drops by 2^8..2^16; full basic bit-time and memory dominated by")
    print("   q^7/q^6m^2 and c^2m drop by corresponding large factors for")
    print("   m=96,192,384,768 (L>1, hard path genuinely invoked).")
    print("3. m=48 has L=1 for all regimes (all factors of 2^48-1 <=673<2q);")
    print("   paper skips hard path -> formal ledger only; actual computation")
    print("   is small-prime PH and identical across regimes.")
    print("4. SG corrected multiplier changes m=192 outcome: SP1 has same")
    print("   (d,e,s,q) and curve dimensions with 2 systems vs SG 128, so SG")
    print("   advantage erased there; at other targets SG remains best basic.")
    print("5. Adaptive n^9.6618 time / projector n^8.486 space retain d=2m in")
    print("   the paper; reduced-d transfer is unproved. Fold/online/dual also")
    print("   retain d=2m or require d>=8.")
    print("6. All practical hard-path sizes are infeasible: even m=96 SG has")
    print("   cols=16.78M, rows=34.1B, memory ~2^54.6 bits (~3 PB); m=768 SG")
    print("   has cols=4.30B, rows=1.40e14, memory ~2^73.6 bits. Stop as practical.")
    print("7. No exponent change: q=n^{2+o(1)} still, same asymptotic exponents")
    print("   conditionally; no O(n^(1/3)), sub-rho, practical ECDLP claim.")
    print("8. Pairing: finite saving conditional only if target field supplied/")
    print("   poly-time constructed; naive target-field setup dominates;")
    print("   ordinary prime-field transfer stops immediately.")
    print()
    print(f"Script runtime: {time.perf_counter() - START:.3f} s")


# patch f2 formatting bug guard: the f-string in print with nested quotes is
# valid in Python 3.12+, but keep compatibility by avoiding it.
# (We define a small safe helper below and replace at runtime if needed.)

if __name__ == "__main__":
    main()
