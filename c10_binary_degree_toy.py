#!/usr/bin/env python3
"""
c10_binary_degree_toy.py

Deterministic exact-arithmetic audit of Idea 7 (C10 binary auxiliary degree
option): can the binary-field auxiliary degree d be chosen by divisibility
n | e*d instead of the paper's default d = 2*n?

Scope:
  * Target field F = F_{2^n}, M = 2^n - 1, small-prime removal through 2q:
    M = S_0 * L, with L unfactored by the algorithm.
  * s = 2^e, q = s^2 = 2^{2e}, J = F_{q^d}, N = q^d - 1.
  * Paper main interpolation threshold (thm:two): s >= 32*d.
  * Paper short-parameter variant (prop:shortparams, h=1): s >= 8*d + 8
    (same two interpolation systems).
  * Paper two-graph variant (prop:sg / eq:sg-search): g=s-2d>0,
    g >= s/log_2(s), g^2 >= 10*s, r=floor(g^2/(5*s)), and the lemma checks.
  * Require exact t(Q)=d, d even, d>=6, d<=2n, n | e*d, curve/twist counts
    and the paper's unit/valuation bounds.  Optional exact-L checks build L by
    deterministic trial division through 2q (no supplied factorization).

No O(n^(1/3)), sub-rho, or practical ECDLP claim is made.  This is a finite
parameter/cost audit only; correctness of the underlying preprint is assumed
conditionally where stated.
"""

import math
import sys
import time

START = time.perf_counter()

MAX_Q_FOR_L = 65536          # exact L construction only when q <= 65536
MAX_PRIME = 2 * MAX_Q_FOR_L  # sieve to 2q = 131072


# ---------------------------------------------------------------------------
# basic exact helpers
# ---------------------------------------------------------------------------

def sieve_primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            start = i * i
            sieve[start:limit + 1:i] = b"\x00" * (((limit - start) // i) + 1)
    return [i for i in range(2, limit + 1) if sieve[i]]


PRIMES = sieve_primes(MAX_PRIME)


def e_pow2_ge(x):
    """Smallest e >= 0 with 2^e >= x (x >= 1)."""
    e = 0
    v = 1
    while v < x:
        v <<= 1
        e += 1
    return e


def lcm_multiple(e_min, m):
    return ((e_min + m - 1) // m) * m


# ---------------------------------------------------------------------------
# interpolation thresholds / minimal e for fixed d, n
# ---------------------------------------------------------------------------

def min_e_main(n, d):
    """Main theorem thm:two: s >= 32*d and n | e*d."""
    m = n // math.gcd(n, d)
    e = lcm_multiple(e_pow2_ge(32 * d), m)
    assert (1 << e) >= 32 * d and (e * d) % n == 0
    return e


def min_e_sp(n, d, h=1):
    """prop:shortparams: s >= (4 + 4/h)*d + 8 and n | e*d."""
    m = n // math.gcd(n, d)
    e = lcm_multiple(e_pow2_ge(4 * d + 8), m)
    while h * ((1 << e) - 4 * d - 8) < 4 * d:
        e += m
    assert h * ((1 << e) - 4 * d - 8) >= 4 * d and (e * d) % n == 0
    return e


def sg_info(e, d):
    """Check prop:sg / eq:sg-search with g = s - 2d.  Returns (ok, dict)."""
    s = 1 << e
    info = {"s": s, "ok": False}
    if s <= 2 * d:
        return False, info
    g = s - 2 * d
    r = (g * g) // (5 * s)
    info["g"] = g
    info["r"] = r
    if g * e < s:                 # g >= s / log_2(s)
        return False, info
    if g * g < 10 * s:            # g^2 >= 10 s
        return False, info
    if r < 2:
        return False, info
    if g < 5 * r:                 # used in Prop sg proof
        return False, info
    if 2 * (d + r) >= s - 1:      # 2(d+r) < s-1
        return False, info
    if s > 10 * (e * e) * r:      # s/r <= 10 (log_2 s)^2
        return False, info
    if g < 10:                    # used in shortgraph proof
        return False, info
    if s * s <= 7 * d:            # q > 7d (m-d>q-d>6d)
        return False, info
    info["ok"] = True
    info["systems_factor"] = (s / r) ** 4   # O((s/r)^4) interpolation systems
    return True, info


def min_e_sg(n, d):
    """Scan e multiples of n/gcd(n,d) for the two-graph variant."""
    m = n // math.gcd(n, d)
    e = m
    cap = 2 * n + 100
    while e <= cap:
        ok, _ = sg_info(e, d)
        if ok:
            assert (e * d) % n == 0
            return e
        e += m
    return None


# ---------------------------------------------------------------------------
# full parameter condition checks (symbolic, independent of factoring L)
# ---------------------------------------------------------------------------

def curve_numbers(e, d, mode):
    """
    mode 'sg':      m = 2d(floor(q/(2d))+1)       (shortgraph.tex lines 316-322)
    mode 'main':    m = 4d(floor(q/(4d))+1)       (parameters.tex eq:curve-count)
    """
    s = 1 << e
    q = s * s
    if mode == "sg":
        m = 2 * d * (q // (2 * d) + 1)
        m_upper = q + 2 * d
    else:
        m = 4 * d * (q // (4 * d) + 1)
        m_upper = q + 4 * d
    trace = q + 1 - m
    T = 2 * (q + 1) - m
    T0 = T // 2
    Gamma = m * T
    cols = q * q + 1 + T
    rows = Gamma + (T0 - 1) * (q + 1) ** 2 + T
    return {
        "s": s, "q": q, "m": m, "m_upper": m_upper, "trace": trace,
        "T": T, "T0": T0, "Gamma": Gamma, "cols": cols, "rows": rows,
        "row_weight": q + 5, "d2": 2 * d, "d4": 4 * d,
    }


def parameter_checks(n, e, d, regime):
    s = 1 << e
    q = s * s
    mode = "sg" if regime == "SG" else "main"
    c = curve_numbers(e, d, mode)
    chk = {}
    chk["d_even"] = (d % 2 == 0)
    chk["d_ge_6"] = (d >= 6)
    chk["d_gt_4"] = (d > 4)
    chk["d_le_2n"] = (d <= 2 * n)
    chk["2d_lt_q"] = (2 * d < q)
    chk["n_divides_ed"] = ((e * d) % n == 0)
    k = (e * d) // n if chk["n_divides_ed"] else None
    chk["k_ge_1"] = (k is not None and k >= 1)
    chk["k_lt_2q"] = (k is not None and k < 2 * q)
    chk["embed_n_divides_2ed"] = ((2 * e * d) % n == 0)
    chk["M_divides_N"] = ((2 * e * d) % n == 0)  # 2^n-1 | 2^{2ed}-1
    chk["q_mid"] = (q < c["m"])
    chk["m_le_upper"] = (c["m"] <= c["m_upper"])
    chk["trace_odd"] = (c["trace"] % 2 == 1)
    chk["hasse_trace_sq_lt_q"] = (c["trace"] * c["trace"] < q)
    chk["four_divides_m"] = (c["m"] % 4 == 0)
    chk["d_divides_m"] = (c["m"] % d == 0)
    chk["T_mod4_eq_2"] = (c["T"] % 4 == 2)
    chk["T0_odd"] = (c["T0"] % 2 == 1)
    chk["T_eq_2T0"] = (c["T"] == 2 * c["T0"])
    chk["2Q_ne_O"] = (d > 2)
    chk["2Rstar_ne_O"] = (d > 2)
    chk["four_r_ne_O_auto_odd_T0"] = (c["T0"] % 2 == 1)
    chk["q_gt_2ds"] = (q > 2 * d * s)
    chk["q_ge_256"] = (q >= 256)
    chk["q_gt_8n"] = (q > 8 * n)
    chk["m_T_lt_2q"] = (0 < c["m"] < 2 * q and 0 < c["T"] < 2 * q)
    if regime == "M":
        chk["interp_margin"] = (s >= 32 * d)
    elif regime == "SP1":
        chk["interp_margin"] = (s >= 8 * d + 8)
    elif regime == "SG":
        ok_sg, info = sg_info(e, d)
        chk["interp_margin"] = ok_sg
    else:
        raise ValueError(regime)
    return chk, c, k


# ---------------------------------------------------------------------------
# exact L construction / exact modular checks (deterministic trial division)
# ---------------------------------------------------------------------------

def build_L(n, q):
    """Deterministic small-prime removal through 2q; no supplied factorization."""
    M = (1 << n) - 1
    lim = 2 * q
    S0 = 1
    for p in PRIMES:
        if p > lim:
            break
        if M % p == 0:
            tmp = M
            pa = 1
            while tmp % p == 0:
                tmp //= p
                pa *= p
            S0 *= pa
    L = M // S0
    assert L * S0 == M
    assert math.gcd(S0, L) == 1
    return M, S0, L


def exact_L_checks(n, e, d, regime):
    s = 1 << e
    q = s * s
    if q > MAX_Q_FOR_L:
        return None
    M, S0, L = build_L(n, q)
    chk, c, k = parameter_checks(n, e, d, regime)
    out = {"M": M, "S0": S0, "L": L, "L_bits": L.bit_length(),
           "L_is_1": (L == 1)}
    # all primes <= 2q removed from L by construction
    out["no_prime_le_2q_divides_L"] = all(
        L % p != 0 for p in PRIMES if p <= 2 * q
    )
    units = [q, q - 1, q + 1, 2 * d, c["m"], c["T"], c["T0"], d]
    out["units_gcd_L"] = [math.gcd(v, L) for v in units]
    out["all_units"] = all(g == 1 for g in out["units_gcd_L"])
    ed = e * d
    if L == 1:
        out["L_divides_sd_minus_1"] = True
        out["valuation_first_order_unit"] = True
        out["pow2_ed_mod_L"] = 0
        out["q_pow_dhalf_mod_L"] = 0
        out["k_gcd_L"] = 1
        out["L_divides_N"] = True
        out["M_divides_N"] = ((1 << (2 * ed)) - 1) % M == 0
        out["quotient_identity_mod_L"] = True
    else:
        out["L_divides_sd_minus_1"] = (pow(2, ed, L) == 1)
        out["pow2_ed_mod_L"] = pow(2, ed, L)
        sd = (1 << ed) - 1
        out["L_divides_sd_minus_1_bigint"] = (sd % L == 0)
        quotient = sd // L
        out["valuation_first_order_unit"] = (math.gcd(quotient, L) == 1)
        out["valuation_quotient_mod_L"] = quotient % L
        out["k"] = k
        out["k_gcd_L"] = math.gcd(k, L)
        out["S0_k_mod_L"] = (S0 * k) % L
        out["quotient_identity_mod_L"] = (
            (quotient - S0 * k) % L == 0
        )
        out["q_pow_dhalf_mod_L"] = pow(q, d // 2, L)
        out["q_pow_dhalf_eq_1"] = (pow(q, d // 2, L) == 1)
        N = (1 << (2 * ed)) - 1
        out["L_divides_N"] = (N % L == 0)
        out["M_divides_N"] = (N % M == 0)
        out["N_over_L_integer"] = (N % L == 0)
    out["k"] = k
    out["k_lt_2q"] = (k is not None and k < 2 * q)
    out["M_divides_N_via_2ed"] = ((2 * ed) % n == 0)
    # exact curve identities / bounds from parameter_checks
    out["curve"] = c
    return out


def negative_valuation_high_k(n, d, e):
    """
    Negative control: L | s^d - 1 but valuation (s^d-1)/L is divisible by a
    prime factor of L.  Uses modular exponentiation modulo L^2 only.
    L is built with the threshold 2q belonging to this (n,e); q is small.
    """
    s = 1 << e
    q = s * s
    M, S0, L = build_L(n, q)
    assert L > 1
    ed = e * d
    assert ed % n == 0
    r = pow(2, ed, L * L)
    assert (r - 1) % L == 0
    t = (r - 1) // L
    return {
        "n": n, "d": d, "e": e, "q": q, "L": L,
        "k": ed // n, "s_d_mod_L2": r,
        "valuation_quotient_gcd_L": math.gcd(t, L),
        "valuation_ok": math.gcd(t, L) == 1,
    }


# ---------------------------------------------------------------------------
# candidate enumeration
# ---------------------------------------------------------------------------

REGIMES = ("M", "SP1", "SG")
REGIME_LONG = {
    "M": "main thm:two (s>=32d)",
    "SP1": "shortparams h=1 (s>=8d+8)",
    "SG": "shortgraph prop:sg",
}

E_FN = {
    "M": min_e_main,
    "SP1": (lambda n, d: min_e_sp(n, d, 1)),
    "SG": min_e_sg,
}


def enumerate_candidates(n, regime):
    fn = E_FN[regime]
    cands = []
    for d in range(6, 2 * n + 1, 2):
        e = fn(n, d)
        if e is None:
            continue
        chk, c, k = parameter_checks(n, e, d, regime)
        # All symbolic conditions except n|ed (which is required) must hold.
        bad = [name for name, ok in chk.items() if not ok]
        if bad:
            raise AssertionError((n, regime, e, d, bad))
        cands.append({"n": n, "e": e, "d": d, "s": 1 << e, "q": 1 << (2 * e),
                      "k": k, "curve": c, "checks": chk})
    cands.sort(key=lambda r: (2 * r["e"], r["d"]))
    return cands


def baseline_paper_main(n):
    d = 2 * n
    e = e_pow2_ge(32 * d)
    chk, c, k = parameter_checks(n, e, d, "M")
    bad = [name for name, ok in chk.items() if not ok]
    if bad:
        raise AssertionError(("baseline", n, bad))
    return {"n": n, "e": e, "d": d, "s": 1 << e, "q": 1 << (2 * e),
            "k": k, "curve": c, "checks": chk}


# ---------------------------------------------------------------------------
# output helpers
# ---------------------------------------------------------------------------

def log2_int(x):
    if x <= 0:
        return float("-inf")
    if x == 1:
        return 0.0
    return math.log2(x)


def fmt_log2(x):
    return f"2^{log2_int(x):.3f}"


def fmt_row_for_target(n, regime, cand, baseline):
    e, d, s, q = cand["e"], cand["d"], cand["s"], cand["q"]
    c = cand["curve"]
    mult = 1.0
    extra = ""
    if regime == "SG":
        ok, info = sg_info(e, d)
        assert ok
        mult = info["systems_factor"]
        extra = (f" g={info['g']} r={info['r']} "
                 f"(s/r)^4={mult:.4g}")
    q_factor = baseline["q"] / q
    rows = c["rows"]
    cols = c["cols"]
    print(f"    {regime:3s} d={d:4d} e={e:2d} s={s:6d} q={q:8d}=2^{2*e:2d} "
          f"q_base/q={q_factor:.6g} k={cand['k']} m={c['m']} "
          f"tr={c['trace']} T={c['T']} T0={c['T0']}{extra}")
    print(f"        J_deg={2*e*d:5d} bits, 2ds+2={2*d*s+2:7d}, "
          f"cols={cols} (~{fmt_log2(cols)}), rows={rows} (~{fmt_log2(rows)}), "
          f"p_row=q+5={c['row_weight']}, interp_factor={mult:.4g}")


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main():
    print("=" * 78)
    print("C10 binary auxiliary degree audit: d by divisibility instead of d=2n")
    print("=" * 78)
    print("Python:", sys.version.split()[0])
    print("Exact integer arithmetic; deterministic trial division up to 2q =", MAX_PRIME)
    print("Sources: Zhang preprint v1.3 build/{main,interpolation,parameters,")
    print("circles,secants,solution,cost,adaptive,projector,shortparams,shortgraph}.tex")
    print()

    TARGETS = [48, 96, 192, 384, 768]

    # ------------------------------------------------------------------
    print("-" * 78)
    print("A. TARGET DEGREES n = 48, 96, 192, 384, 768")
    print("-" * 78)
    print("Paper main baseline: d=2n, s=2^{ceil log2(32d)}=2^{ceil log2(64n)}.")
    print("For each regime we enumerate every even d in [6,2n] with smallest e")
    print("satisfying n|e*d and the regime threshold; table shows the min-q")
    print("candidate (tie: smallest d). 'valid_d' counts all enumerated d.")
    print()

    target_summary = {}
    for n in TARGETS:
        base = baseline_paper_main(n)
        cb = base["curve"]
        print(f"### n = {n}")
        print(f"  PAPER-MAIN BASELINE: d={base['d']} e={base['e']} s={base['s']} "
              f"q={base['q']}=2^{2*base['e']} k={base['k']} m={cb['m']} "
              f"tr={cb['trace']} T={cb['T']} T0={cb['T0']}")
        print(f"      cols={cb['cols']} (~{fmt_log2(cb['cols'])}), "
              f"rows={cb['rows']} (~{fmt_log2(cb['rows'])}), "
              f"p_row={cb['row_weight']}, 2ds+2={2*base['d']*base['s']+2}")
        target_summary[n] = {"baseline": base, "best": {}}
        for regime in REGIMES:
            cands = enumerate_candidates(n, regime)
            best = cands[0]
            target_summary[n]["best"][regime] = best
            q_improved = sum(1 for c in cands if c["e"] < base["e"])
            d_smaller = sum(1 for c in cands if c["d"] < 2 * n)
            best_e_ds = sorted({c["d"] for c in cands if c["e"] == best["e"]})
            best_q_ds = sorted({c["d"] for c in cands if c["e"] == best["e"]})
            print(f"  [{REGIME_LONG[regime]}]")
            print(f"      valid_d={len(cands)} (all even 6..2n: {n-2}), "
                  f"q_better_than_baseline={q_improved}, d<2n={d_smaller}, "
                  f"min_feasible_e={best['e']}, d_at_min_e={best_e_ds}")
            print(f"      baseline e={base['e']} -> best e={best['e']} "
                  f"(log2 q saving={2*(base['e']-best['e'])})")
            print("      top 5 (e,d):", [(c["e"], c["d"]) for c in cands[:5]])
            fmt_row_for_target(n, regime, best, base)

            # exact L checks for every best candidate whose q is small enough
            ex = exact_L_checks(n, best["e"], best["d"], regime)
            if ex is not None:
                print(f"      EXACT-L CHECK (trial division through 2q={2*best['q']}): "
                      f"L_bits={ex['L_bits']} L==1:{ex['L_is_1']} "
                      f"no_small_p|L:{ex['no_prime_le_2q_divides_L']} "
                      f"all_units:{ex['all_units']} "
                      f"L|s^d-1:{ex['L_divides_sd_minus_1']} "
                      f"val_unit:{ex['valuation_first_order_unit']} "
                      f"q^(d/2)=1:{ex.get('q_pow_dhalf_eq_1', True)} "
                      f"k={ex['k']} k<2q:{ex['k_lt_2q']} "
                      f"M|N:{ex['M_divides_N']}")
                if not ex["L_is_1"]:
                    print(f"          identity ((s^d-1)/L) mod L ="
                          f" {ex['valuation_quotient_mod_L']}; "
                          f"(S0*k) mod L = {ex['S0_k_mod_L']}; "
                          f"gcd(k,L)={ex['k_gcd_L']}; "
                          f"pow(q,d/2,L)={ex['q_pow_dhalf_mod_L']}")
            else:
                print(f"      EXACT-L CHECK skipped: q={best['q']} > {MAX_Q_FOR_L}")
        print()

    # ------------------------------------------------------------------
    print("-" * 78)
    print("B. L-DEPENDENCE TEST: relax n|ed to exact L | s^d-1 + valuation")
    print("-" * 78)
    print("For each target n and each e below its best SG e, every even d in")
    print("[6,2n] satisfying some interpolation threshold and embedding n|2ed")
    print("is tested with the exact L built by trial division (no supplied")
    print("factorization).  This checks whether special factors of 2^n-1 can")
    print("beat n|e*d.")
    for n in TARGETS:
        best_e = target_summary[n]["best"]["SG"]["e"]
        total_pass = []
        details = []
        for e in range(1, best_e):
            s = 1 << e
            q = s * s
            if q > MAX_Q_FOR_L:
                details.append((e, "q>limit", []))
                continue
            M, S0, L = build_L(n, q)
            passed = []
            for d in range(6, 2 * n + 1, 2):
                if not (s > 2 * d or s >= 4 * d + 8):
                    continue
                if (2 * e * d) % n != 0:
                    continue
                ed = e * d
                if L == 1:
                    ok = True
                else:
                    if pow(2, ed, L) != 1:
                        continue
                    sd = (1 << ed) - 1
                    if sd % L != 0:
                        continue
                    if math.gcd(sd // L, L) != 1:
                        continue
                    ok = True
                if ok:
                    passed.append(d)
            if passed:
                total_pass.append((e, passed))
            details.append((e, f"L_bits={L.bit_length()}", passed[:5]))
        print(f"  n={n}: best SG e={best_e}; smaller-e L-dependent passes:",
              total_pass if total_pass else "NONE")
        print("      per-e (e, Lbits, first passing d):",
              [(e, tag, ds) for e, tag, ds in details])
    print()

    # ------------------------------------------------------------------
    print("-" * 78)
    print("C. OTHER EVEN/COMPOSITE n (scan n=4..120 even)")
    print("-" * 78)
    even_rows = []
    for n in range(4, 121, 2):
        base_e = e_pow2_ge(64 * n)
        bests = {}
        for regime in REGIMES:
            cands = enumerate_candidates(n, regime)
            bests[regime] = cands[0]
        even_rows.append((n, base_e, bests))
    show = [4, 6, 8, 10, 12, 18, 24, 30, 36, 42, 48, 60, 72, 84, 96, 120]
    print("Selected even n: base=(e_base main d=2n); M=(e,d); SP1=(e,d); SG=(e,d)")
    for n, base_e, bests in even_rows:
        if n not in show:
            continue
        def ed(reg):
            b = bests[reg]
            return f"(e={b['e']},d={b['d']})"
        print(f"  n={n:3d} base_e={base_e:2d} q_exp={2*base_e:2d} | "
              f"M={ed('M'):12s} SP1={ed('SP1'):12s} SG={ed('SG'):12s} "
              f"q_SG=2^{2*bests['SG']['e']}")
    print()
    for regime in REGIMES:
        imp = [r for r in even_rows if r[2][regime]["e"] < r[1]]
        notimp = [r[0] for r in even_rows if r[2][regime]["e"] >= r[1]]
        dsmall = sum(1 for r in even_rows if r[2][regime]["d"] < 2 * r[0])
        maxsave = max(r[1] - r[2][regime]["e"] for r in even_rows)
        arg = [r[0] for r in even_rows if r[1] - r[2][regime]["e"] == maxsave]
        print(f"  {regime:3s}: q_improved={len(imp)}/{len(even_rows)}, "
              f"d<2n={dsmall}/{len(even_rows)}, "
              f"max log2(q_base/q)={2*maxsave} at n={arg[:12]}, "
              f"not_improved={notimp}")
    # distribution of minimal SG e
    from collections import defaultdict
    dist = defaultdict(list)
    for n, base_e, bests in even_rows:
        dist[bests["SG"]["e"]].append(n)
    print("  SG minimal-e distribution on even n=4..120:")
    for e in sorted(dist):
        print(f"      e={e}: {len(dist[e])} values, e.g. {dist[e][:16]}")
    print()

    # odd prime contrast
    print("-" * 78)
    print("D. ODD-PRIME n CONTRAST (primes 5..97)")
    print("-" * 78)
    odd_primes = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
                  53, 59, 61, 67, 71, 73, 79, 83, 89, 97]
    forced_M = []
    forced_SG = []
    exceptions = []
    for n in odd_primes:
        base_e = e_pow2_ge(64 * n)
        bM = enumerate_candidates(n, "M")[0]
        bSG = enumerate_candidates(n, "SG")[0]
        if bM["d"] == 2 * n:
            forced_M.append(n)
        if bSG["d"] == 2 * n:
            forced_SG.append(n)
        if bM["d"] != 2 * n or bSG["d"] != 2 * n:
            exceptions.append((n, bM["e"], bM["d"], bSG["e"], bSG["d"]))
        if n in (5, 7, 11, 13):
            print(f"  n={n}: base_e={base_e} M=(e={bM['e']},d={bM['d']}) "
                  f"SG=(e={bSG['e']},d={bSG['d']})")
    print(f"  main d=2n forced for {len(forced_M)}/{len(odd_primes)} primes; "
          f"SG forced for {len(forced_SG)}/{len(odd_primes)} primes")
    print("  exceptions where min-q candidate has d<2n:",
          exceptions if exceptions else "NONE")
    print()

    # ------------------------------------------------------------------
    print("-" * 78)
    print("E. NEGATIVE CONTROLS (exact condition failures)")
    print("-" * 78)

    # E1: L divisibility fails even though n | 2ed and all other SG tests pass
    n, e, d = 96, 6, 8
    s, q = 1 << e, 1 << (2 * e)
    M, S0, L = build_L(n, q)
    chk, c, k = parameter_checks(n, e, d, "SG")
    fails = [name for name, ok in chk.items() if not ok]
    print("E1. L-divisibility failure: n=96, e=6, d=8, s=64, q=4096")
    print(f"    parameter_checks fails: {fails}")
    print(f"    n|2ed: {(2*e*d)%n==0}, n|ed: {(e*d)%n==0}, k_raw=e*d/n={e*d/n}")
    print(f"    2^(ed) mod L = {pow(2,e*d,L)} (need 1); "
          f"L|s^d-1: {((1<<(e*d))-1)%L==0}")
    print(f"    For comparison, same (e,d)=(6,8) at n=48 has L=1 and passes.")
    print()

    # E2: valuation failure at L^2 with L | s^d-1 but (s^d-1)/L not unit.
    # d is deliberately huge (> 2n and outside the interpolation margin);
    # this is exactly what lets k=ed/n exceed 2q and share a prime with L.
    nv = negative_valuation_high_k(96, 16 * 65537, 6)
    print("E2. First-order valuation failure: n=96, e=6, "
          "d=16*65537=1048592, q=4096 (L from 2q=8192)")
    print(f"    k=ed/n={nv['k']}, L={nv['L']} (bits={nv['L'].bit_length()}), "
          f"k>2q={nv['k']>2*4096}, d>2n={nv['d']>192}")
    print(f"    s^d mod L^2 = {nv['s_d_mod_L2']} (so L | s^d-1)")
    print(f"    gcd((s^d-1)/L, L) = {nv['valuation_quotient_gcd_L']} "
          f"(!=1; valuation_first_order_unit={nv['valuation_ok']})")
    print("    For every candidate with n|ed, d<=2n and s above the paper's")
    print("    interpolation threshold, k=ed/n <= 2e < 2q < every prime of L;")
    print("    hence gcd(k,L)=1 and the first-order valuation is automatic.")
    print()

    # E3: parity failure d odd
    n, e, d = 18, 6, 9
    chk, c, k = parameter_checks(n, e, d, "SG")
    fails = [name for name, ok in chk.items() if not ok]
    print("E3. Parity failure: n=18, e=6, d=9 (odd), s=64, q=4096")
    print(f"    parameter_checks fails: {fails}")
    print(f"    n|ed: {(e*d)%n==0}, k={k}, SG margin: {chk['interp_margin']}, "
          f"T={c['T']}, T0={c['T0']}")
    print(f"    Because d is odd, H=<Q> has odd order and T cap H={{O}} (size 1),")
    print(f"    so |phi(T)|=|T|={c['T']} != |T0|={c['T0']}; "
          f"also 4|m? {c['m']%4==0}, d|m? {c['m']%d==0}.")
    print()

    # E4: curve count / Hasse failure (interpolation margin also fails)
    n, e, d = 10, 4, 10
    s = 1 << e
    chk, c, k = parameter_checks(n, e, d, "M")
    fails = [name for name, ok in chk.items() if not ok]
    print("E4. Curve-count failure: n=10, e=4, d=10, s=16, q=256 (main m formula)")
    print(f"    parameter_checks fails: {fails}")
    print(f"    m={c['m']}, trace q+1-m={c['trace']}, "
          f"trace^2={c['trace']**2} >= q={c['q']}? "
          f"{c['trace']**2 >= c['q']}")
    print(f"    s<32d: {s<32*d}; s<4d: {s<4*d}; trace^2>=q (Hasse fails).")
    print()

    # E5: 2Q=O and d>4 failure
    n, e, d = 6, 6, 2
    chk, c, k = parameter_checks(n, e, d, "SG")
    fails = [name for name, ok in chk.items() if not ok]
    print("E5. 2Q=O failure: n=6, e=6, d=2, s=64, q=4096")
    print(f"    parameter_checks fails: {fails}")
    print(f"    n|ed: {(e*d)%n==0}, Q of order d=2 => 2Q=O; "
          f"T={c['T']}, T0={c['T0']}, m={c['m']}")
    print("    Also d=2 <= 4 violates d>4 (evaluation degree), and R_* order")
    print("    may be 2, so 2R_*=O is not excluded.")
    print()

    # E6: interpolation inequality failure only
    n, e, d = 48, 7, 48
    chk, c, k = parameter_checks(n, e, d, "SG")
    fails = [name for name, ok in chk.items() if not ok]
    ok_sg, info = sg_info(e, d)
    print("E6. Interpolation inequality failure: n=48, e=7, d=48, s=128, q=16384")
    print(f"    parameter_checks fails: {fails} (SG info: g={info.get('g')}, "
          f"g^2={info.get('g',0)**2}, 10s={10*(1<<e)}, "
          f"r={info.get('r')})")
    print(f"    n|ed: {(e*d)%n==0}, k={k}, curve trace={c['trace']}, "
          f"|trace|<s: {abs(c['trace'])<(1<<e)}, T%4={c['T']%4}, "
          f"2Q!=O: {d>2}")
    print("    Main needs s>=32d=1536; SP h=1 needs s>=8d+8=392; SG needs")
    print("    g^2>=10s (1024<1280) and r>=2 (here r=1).")
    print()

    # E7: d=2n forced obstruction on odd prime n (example n=101)
    n = 101
    base_e = e_pow2_ge(64 * n)
    bM = enumerate_candidates(n, "M")[0]
    bSG = enumerate_candidates(n, "SG")[0]
    print("E7. Odd-prime obstruction example n=101:")
    print(f"    base main e={base_e}, d=2n=202; M best e={bM['e']},d={bM['d']}; "
          f"SG best e={bSG['e']},d={bSG['d']}")
    print("    For odd prime n and e<n (all cost-relevant e), gcd(n,e)=1,")
    print("    so n|ed forces n|d; d even forces 2n|d; d<=2n forces d=2n.")
    print()

    # ------------------------------------------------------------------
    print("-" * 78)
    print("F. COST SCALING SUMMARY FOR TARGET BEST CANDIDATES")
    print("-" * 78)
    print("Orders from cost.tex lines130-134 & circles.tex lines139-142:")
    print("  c_cols ~ q^2, a_rows ~ q^3, p_row = q+5 ~ q, J-degree = 2ed bits.")
    print("Paper eq:time bit-time terms: (a/b+1)c^2 n + a p c n^2 + a b c n")
    print("  + c^3 n^2 + a c n^3 with b=n; literal q-scaling ~ q^7 vs q^6 n^2.")
    print()
    for n in TARGETS:
        base = target_summary[n]["baseline"]
        qb = base["q"]
        print(f"n={n}: baseline main q=2^{2*base['e']} (d={base['d']}, e={base['e']})")
        for regime in REGIMES:
            b = target_summary[n]["best"][regime]
            q = b["q"]
            ratio = qb // q
            c = b["curve"]
            mult = 1.0
            if regime == "SG":
                ok, info = sg_info(b["e"], b["d"])
                mult = info["systems_factor"]
            print(f"  {regime:3s}: d={b['d']:4d} e={b['e']:2d} q=2^{2*b['e']:2d} "
                  f"q_base/q={ratio:6d} | c_cols*={qb**2//q**2:8d} "
                  f"a_rows*={ratio**3:12d} p*qfactor={ratio:6d} | "
                  f"J_bits={2*b['e']*b['d']:4d} interp_factor={mult:.4g}")
    print()

    elapsed = time.perf_counter() - START
    print("=" * 78)
    print(f"Runtime (internal, perf_counter): {elapsed:.3f} s")
    print("All checks deterministic; only this runtime line varies between runs.")
    print("=" * 78)


if __name__ == "__main__":
    main()
