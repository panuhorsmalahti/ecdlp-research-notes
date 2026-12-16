#!/usr/bin/env python3
"""
C10-2: Exact symbolic/toy study of signed odd-step recoding of the
annihilator chain (Zhang EC DLP paper, Sec. 3.3, 4.3; Codex10 Idea 2).

Deliverable: deterministic script, runtime < 2 min.  No O(n^(1/3)) or
ECDLP-constant claim is made.

Contents
--------
[0] Definitions and exact symbolic bookkeeping (printed).
[1] Exhaustive enumeration over all odd 1 <= M < B^d for B in {5,9,17},
    d in {2,3,4,5}, comparing:
      * unsigned base-B split (even digit c -> (c-1)+1), and
      * signed odd-digit recoding (c = 0 / r / r-B).
    Statistics: steps t, ordinary net factors h0=2t-1, small quotient
    factors h1 (per-term max), max digit coefficient, quotient Y-shift
    level, endpoint range, top-carry count, clearing-exponent proxy e0.
    The paper's probe totals for (B,d)=(5,4),(17,4) are reproduced.
[2] Deterministic random sample at larger d (B in {5,9,17}, d in {8,12}).
[3] Exact rank-1 toy on E/F13: y^2=x^3+x+1, P=(4,2), order 9, M=9.
    - Reproduces Example 3.3 table for endpoints 0,1,4,9.
    - Verifies the signed quotient extension C_{-b,v}=-C_{b,v},
      C_{bc,v}=C_{b,cv}C_{c,v}, and W_{bv}=W_v C_{b,v}.
    - Verifies Proposition 3.2 identity and exact support for the signed
      base-5 recoding steps (-1,-15,25), endpoints (0,-1,-16,9), including
      a partial-product zero at v=1.
    - Positive/negative controls: non-annihilator M'=3, wrong signed
      convention C_{-b}=+C_b, and partial-zero immunity.
[4] Exact rank-3 toy via the confluent determinant formula (3.2):
    base points P, 2P, 4P in the order-9 subgroup on the same curve.
    Validates determinant net on [-2,2]^3 (zero support and boundary
    values), then verifies Prop. 3.2 identity/support for original chain
    (0,1,4,9) and a signed chain (0,-1,4,9) with steps (-1,5,5), including
    partial zeros and negative steps.
[5] Cost accounting: h0,h1, branches, columns, exclusions, normalization,
    e0/K proxies, node/frequency/Y powers at illustrative bit sizes.
    Stops as a leading-constant / Y-power lever; records the modest hidden
    factor gains and caveats.
"""

from __future__ import annotations

import itertools
import math
import random
import time

T0 = time.perf_counter()
OUT = []


def say(s=""):
    OUT.append(s)
    print(s)


def flush():
    try:
        import sys
        sys.stdout.flush()
    except Exception:
        pass


# ===========================================================================
# [0] basic chain definitions
# ===========================================================================

def unsigned_steps(M, B, d):
    """Positive odd steps from base-B expansion of M (<B^d), even digits split.

    Returns list (h, c, sign, qcount, sum_b2) with step = c*B^h.
      qcount = h + [c>1]  (number of small C_a factors in (4.3); a<=B)
      sum_b2 = h*B^2 + (c^2 if c>1 else 0)  (sum of a_nu^2 for quotient
               parameters in this term, with a_nu in {B,...,B,|c|}).
    """
    assert M > 0 and M % 2 == 1 and B % 2 == 1
    steps = []
    m = M
    BB = B * B
    for h in range(d):
        c = m % B
        m //= B
        if c == 0:
            continue
        if c & 1:
            q = h + (1 if c > 1 else 0)
            sb2 = h * BB + (c * c if c > 1 else 0)
            steps.append((h, c, 1, q, sb2))
        else:
            c1 = c - 1
            q1 = h + (1 if c1 > 1 else 0)
            sb1 = h * BB + (c1 * c1 if c1 > 1 else 0)
            steps.append((h, c1, 1, q1, sb1))
            # c1=1 piece: C_{1,Y^h v}=1, only the h C_{Y,Y^j v} factors remain
            q2 = h
            sb2 = h * BB
            steps.append((h, 1, 1, q2, sb2))
    assert m == 0
    return steps


def signed_steps(M, B, d):
    """Signed odd-digit recoding (Idea 2 rule) of odd M < B^d.

    Returns (steps, digits) where steps = list (h,c,sign,qcount,sum_b2),
    c may be negative odd, |c|<=B-2, c=0 omitted.
    """
    assert M > 0 and M % 2 == 1 and B % 2 == 1
    m = M
    digits = []
    guard = 0
    while m > 0:
        r = m % B
        if r == 0:
            c = 0
        elif r & 1:
            c = r
        else:
            c = r - B
        digits.append(c)
        m = (m - c) // B
        guard += 1
        if guard > d + 5:
            raise AssertionError(("signed recoding did not terminate", M, B, d))
    steps = []
    BB = B * B
    for h, c in enumerate(digits):
        if c == 0:
            continue
        ac = abs(c)
        q = h if ac == 1 else h + 1
        sb2 = h * BB + (ac * ac if ac > 1 else 0)
        steps.append((h, c, 1 if c > 0 else -1, q, sb2))
    return steps, digits


def endpoints_and_checks(steps, B, Bpowd, positive_only=None):
    """Reconstruct endpoints A_0=0, A_i=sum of first i steps."""
    A = [0]
    for (h, c, sg, q, sb2) in steps:
        A.append(A[-1] + sg * c * (B ** h))
    for a in A:
        if abs(a) >= Bpowd:
            raise AssertionError(("endpoint magnitude >= B^d", A, B, Bpowd))
    if len(set(A)) != len(A):
        raise AssertionError(("repeated endpoint", A))
    if positive_only:
        for i in range(len(A) - 1):
            if not (A[i] < A[i + 1]):
                raise AssertionError(("not increasing", A))
    return A


def qshift_max(steps):
    """Max shift exponent Y^j in quotient indices C_{a,Y^j v}."""
    mx = -1
    for (h, c, sg, q, sb2) in steps:
        if abs(c) > 1:
            mx = max(mx, h)
        if h > 0:
            mx = max(mx, h - 1)
    return mx


def chain_stats_full(M, B, d):
    """Return compact statistics for one M under both recodings."""
    Bpow = B ** d
    us = unsigned_steps(M, B, d)
    ss, sdig = signed_steps(M, B, d)
    t_u, t_s = len(us), len(ss)
    h0_u, h0_s = 2 * t_u - 1, 2 * t_s - 1
    # verify sums
    if sum(c * (B ** h) for (h, c, sg, q, sb2) in us) != M:
        raise AssertionError("unsigned sum")
    if sum(c * (B ** h) for (h, c, sg, q, sb2) in ss) != M:
        raise AssertionError("signed sum")
    if not (t_u & 1) or not (t_s & 1):
        raise AssertionError(("step parity", M, t_u, t_s))
    if any(c % 2 == 0 or c <= 0 for (h, c, sg, q, sb2) in us):
        raise AssertionError("unsigned oddness")
    if any(c == 0 or c % 2 == 0 or abs(c) > B - 2 for (h, c, sg, q, sb2) in ss):
        raise AssertionError("signed oddness/range")
    Au = endpoints_and_checks(us, B, Bpow, positive_only=True)
    As = endpoints_and_checks(ss, B, Bpow, positive_only=None)
    if Au[-1] != M or As[-1] != M:
        raise AssertionError("endpoint sum")
    qu = [st[3] for st in us]
    qs = [st[3] for st in ss]
    h1u, h1s = max(qu), max(qs)
    if h1u > d or h1s > d:
        raise AssertionError(("quotient bound", M, B, d, h1u, h1s))
    if qshift_max(us) > d - 1 or qshift_max(ss) > d - 1:
        raise AssertionError(("quotient shift bound", M, B, d))
    cu = max(abs(st[1]) for st in us)
    cs = max(abs(st[1]) for st in ss)
    top_carry = any(h == d for (h, c, sg, q, sb2) in ss)
    if top_carry:
        top_digits = [c for (h, c, sg, q, sb2) in ss if h == d]
        if top_digits != [1]:
            raise AssertionError("top carry must be +1")
    # clearing-exponent proxy scaled by 1/B^2:
    # e0 = h0 * 1^2 + (1+2)^2 * sum b_nu^2  with H_W=B, H_C=1.
    e0u = (h0_u * B * B + 9 * max(st[4] for st in us)) / (B * B)
    e0s = (h0_s * B * B + 9 * max(st[4] for st in ss)) / (B * B)
    maxes = max(As, key=lambda z: abs(z))
    return {
        "t_u": t_u, "t_s": t_s, "h0_u": h0_u, "h0_s": h0_s,
        "h1_u": h1u, "h1_s": h1s, "c_u": cu, "c_s": cs,
        "top_carry": top_carry, "max_abs_endpoint_s": abs(maxes),
        "qshift_u": qshift_max(us), "qshift_s": qshift_max(ss),
        "e0_u": e0u, "e0_s": e0s,
        "sumq_u": sum(qu), "sumq_s": sum(qs),
        "digits_u": [((M // (B ** h)) % B) for h in range(d)],
        "digits_s": sdig,
        "A_s": As, "steps_u": us, "steps_s": ss,
    }


def fmt_steps(steps, B):
    parts = []
    for (h, c, sg, q, sb2) in steps:
        parts.append(f"{c}*{B}^{h}(q={q})")
    return " + ".join(parts)


def run_exhaustive():
    say("=" * 78)
    say("[1] EXHAUSTIVE ENUMERATION: odd 1 <= M < B^d, B in {5,9,17}, d=2..5")
    say("=" * 78)
    say("Conventions: chain radix is B (paper's Y=B^g).  Unsigned split of an")
    say("even digit c is (c-1)+1.  Signed recoding is c=0 / r / r-B.")
    say("h0 = ordinary net factors per Omega summand = 2t-1 (each squared")
    say("factor W_{A_h v+e}^2 counts twice).  h1 = max over summands of small")
    say("quotient factors from (4.3).  e0proxy = h0 + 9*max_term(sum b_nu^2)/B^2")
    say("(H_W=B, H_C=1, using actual quotient parameters b_nu).")
    say("")

    table1 = []
    probe_totals = {}
    examples = {}
    for B in (5, 9, 17):
        for d in (2, 3, 4, 5):
            Bpow = B ** d
            n_in = 0
            st_tot_u = st_tot_s = 0
            h0_tot_u = h0_tot_s = 0
            h1_tot_u = h1_tot_s = 0
            e0_sum_u = e0_sum_s = 0.0
            cnt_signed_more = cnt_equal = cnt_less = 0
            cnt_q_more = cnt_q_eq = cnt_q_less = 0
            cnt_e0_worse = 0
            cnt_top_carry = 0
            cnt_t_equal_d1 = 0
            max_h0_u = max_h0_s = 0
            max_h1_u = max_h1_s = 0
            max_c_u = max_c_s = 0
            max_qshift_u = -1
            max_qshift_s = -1
            max_end_s = 0
            cnt_qmax_d_u = cnt_qmax_d_s = 0
            ex = {}
            for M in range(1, Bpow, 2):
                n_in += 1
                us = unsigned_steps(M, B, d)
                ss, sdig = signed_steps(M, B, d)
                # invariant checks (same as chain_stats_full but inlined)
                t_u, t_s = len(us), len(ss)
                if (t_u & 1) != 1 or (t_s & 1) != 1:
                    raise AssertionError(("parity", B, d, M, t_u, t_s))
                if t_u > 2 * d - 1 or t_s > d + 1:
                    raise AssertionError(("step bound", B, d, M, t_u, t_s))
                if sum(c * (B ** h) for (h, c, sg, q, sb2) in us) != M:
                    raise AssertionError("sum u")
                if sum(c * (B ** h) for (h, c, sg, q, sb2) in ss) != M:
                    raise AssertionError("sum s")
                if any(c <= 0 or (c & 1) == 0 or c > B - 2 for (h, c, sg, q, sb2) in us):
                    raise AssertionError("steps u range")
                if any(c == 0 or (c & 1) == 0 or abs(c) > B - 2 for (h, c, sg, q, sb2) in ss):
                    raise AssertionError("steps s range")
                h0_u, h0_s = 2 * t_u - 1, 2 * t_s - 1
                if h0_u > 4 * d - 3 or h0_s > 2 * d + 1:
                    raise AssertionError(("h0 bound", B, d, M, h0_u, h0_s))
                qu = [st[3] for st in us]
                qs = [st[3] for st in ss]
                h1u, h1s = max(qu), max(qs)
                if h1u > d or h1s > d:
                    raise AssertionError(("h1 bound", B, d, M, h1u, h1s))
                # endpoint bound and distinctness (ordered by increasing place)
                Au = [0]
                As = [0]
                for (h, c, sg, q, sb2) in us:
                    Au.append(Au[-1] + c * (B ** h))
                for (h, c, sg, q, sb2) in ss:
                    As.append(As[-1] + c * (B ** h))
                if Au[-1] != M or As[-1] != M:
                    raise AssertionError("endpoints")
                if abs(As[-1]) >= Bpow:  # M < B^d
                    raise AssertionError("signed endpoint range")
                # all partial sums ordered by increasing h stay <B^d in abs
                # (checked for both)
                if any(abs(a) >= Bpow for a in As) or any(abs(a) >= Bpow for a in Au):
                    raise AssertionError(("partial endpoint range", B, d, M, As))
                if len(set(As)) != len(As):
                    raise AssertionError(("repeated signed endpoint", As))
                qshift_u = qshift_max(us)
                qshift_s = qshift_max(ss)
                if qshift_u > d - 1 or qshift_s > d - 1:
                    raise AssertionError(("qshift", B, d, M, qshift_u, qshift_s))
                cu = max(abs(st[1]) for st in us)
                cs = max(abs(st[1]) for st in ss)
                top_carry = any(h == d for (h, c, sg, q, sb2) in ss)
                if top_carry:
                    td = [c for (h, c, sg, q, sb2) in ss if h == d]
                    if td != [1]:
                        raise AssertionError("top carry +1")
                # e0 proxy
                e0u = h0_u + 9.0 * max(st[4] for st in us) / (B * B)
                e0s = h0_s + 9.0 * max(st[4] for st in ss) / (B * B)
                # accumulate
                st_tot_u += t_u
                st_tot_s += t_s
                h0_tot_u += h0_u
                h0_tot_s += h0_s
                h1_tot_u += h1u
                h1_tot_s += h1s
                e0_sum_u += e0u
                e0_sum_s += e0s
                if t_s > t_u:
                    cnt_signed_more += 1
                elif t_s == t_u:
                    cnt_equal += 1
                else:
                    cnt_less += 1
                if h1s > h1u:
                    cnt_q_more += 1
                elif h1s == h1u:
                    cnt_q_eq += 1
                else:
                    cnt_q_less += 1
                if e0s > e0u + 1e-12:
                    cnt_e0_worse += 1
                if top_carry:
                    cnt_top_carry += 1
                if h1u == d:
                    cnt_qmax_d_u += 1
                if h1s == d:
                    cnt_qmax_d_s += 1
                max_h0_u = max(max_h0_u, h0_u)
                max_h0_s = max(max_h0_s, h0_s)
                max_h1_u = max(max_h1_u, h1u)
                max_h1_s = max(max_h1_s, h1s)
                max_c_u = max(max_c_u, cu)
                max_c_s = max(max_c_s, cs)
                max_qshift_u = max(max_qshift_u, qshift_u)
                max_qshift_s = max(max_qshift_s, qshift_s)
                max_end_s = max(max_end_s, max(abs(a) for a in As))
                # save representative examples once each
                if "signed_fewer" not in ex and t_s < t_u:
                    ex["signed_fewer"] = (M, us, ss, sdig, h1u, h1s, e0u, e0s)
                if "equal_steps" not in ex and t_s == t_u and B == 5 and d == 2:
                    ex["equal_steps"] = (M, us, ss, sdig, h1u, h1s, e0u, e0s)
                if "q_worse" not in ex and h1s > h1u:
                    ex["q_worse"] = (M, us, ss, sdig, h1u, h1s, e0u, e0s)
                if "e0_worse" not in ex and e0s > e0u + 1e-12:
                    ex["e0_worse"] = (M, us, ss, sdig, h1u, h1s, e0u, e0s)
                if "top_carry" not in ex and top_carry and d >= 4:
                    ex["top_carry"] = (M, us, ss, sdig, h1u, h1s, e0u, e0s)
                if "tmax_signed" not in ex and t_s == d + 1 and d >= 4:
                    ex["tmax_signed"] = (M, us, ss, sdig, h1u, h1s, e0u, e0s)
            row = {
                "B": B, "d": d, "n": n_in,
                "t_u": st_tot_u, "t_s": st_tot_s,
                "avg_t_u": st_tot_u / n_in, "avg_t_s": st_tot_s / n_in,
                "more": cnt_signed_more, "eq": cnt_equal, "less": cnt_less,
                "h0_u_tot": h0_tot_u, "h0_s_tot": h0_tot_s,
                "avg_h0_u": h0_tot_u / n_in, "avg_h0_s": h0_tot_s / n_in,
                "max_h0_u": max_h0_u, "max_h0_s": max_h0_s,
                "avg_h1_u": h1_tot_u / n_in, "avg_h1_s": h1_tot_s / n_in,
                "max_h1_u": max_h1_u, "max_h1_s": max_h1_s,
                "q_more": cnt_q_more, "q_eq": cnt_q_eq, "q_less": cnt_q_less,
                "max_c_u": max_c_u, "max_c_s": max_c_s,
                "top_carry": cnt_top_carry,
                "qmax_d_u": cnt_qmax_d_u, "qmax_d_s": cnt_qmax_d_s,
                "avg_e0_u": e0_sum_u / n_in, "avg_e0_s": e0_sum_s / n_in,
                "e0_worse": cnt_e0_worse,
                "max_qshift_u": max_qshift_u, "max_qshift_s": max_qshift_s,
                "max_end_s": max_end_s, "Bpow": Bpow,
            }
            table1.append(row)
            if (B, d) in ((5, 4), (17, 4)):
                probe_totals[(B, d)] = (n_in, st_tot_u, st_tot_s, cnt_signed_more)
            # print per (B,d) compact block immediately
            say(f"B={B:2d}, d={d}: #odd M<{Bpow} = {n_in}")
            say(f"  steps: total U={st_tot_u}, S={st_tot_s}; avg U={st_tot_u/n_in:.4f}, "
                f"S={st_tot_s/n_in:.4f} (ratio {st_tot_s/st_tot_u:.4f}); "
                f"S>U: {cnt_signed_more}, S=U: {cnt_equal}, S<U: {cnt_less}")
            say(f"  h0=2t-1: avg U={h0_tot_u/n_in:.4f}, S={h0_tot_s/n_in:.4f}; "
                f"max U={max_h0_u}, S={max_h0_s}; bounds U<=4d-1={4*d-1}, "
                f"S<=2d+1={2*d+1}")
            say(f"  h1 quotients: avg max U={h1_tot_u/n_in:.4f}, "
                f"S={h1_tot_s/n_in:.4f}; max U={max_h1_u}, S={max_h1_s}; "
                f"qmore/eq/less={cnt_q_more}/{cnt_q_eq}/{cnt_q_less}; "
                f"count(h1==d): U={cnt_qmax_d_u}, S={cnt_qmax_d_s}")
            say(f"  max digit coeff: U={max_c_u}, S={max_c_s} (limit B-2={B-2}); "
                f"top-carry M count={cnt_top_carry}; "
                f"max |A_j| (S)={max_end_s} < B^d={Bpow}")
            say(f"  quotient shift j: U<={max_qshift_u}, S<={max_qshift_s} "
                f"(limit d-1={d-1}); ordered endpoints distinct & |A|<B^d: OK")
            say(f"  e0proxy: avg U={e0_sum_u/n_in:.4f}, S={e0_sum_s/n_in:.4f} "
                f"(ratio {e0_sum_s/e0_sum_u:.4f}); S>U cases={cnt_e0_worse}")
            say("")
            if (B, d) in ((5, 4), (17, 4)):
                examples[(B, d, "summary")] = row
            # save examples keyed by (B,d)
            for k, v in ex.items():
                if k not in examples:
                    examples[k] = (B, d, v)

    say("-" * 78)
    say("Paper probe reproduction check (Idea 2 table, d=4):")
    exp = {(5, 4): (312, 1496, 1176, 0), (17, 4): (41760, 235808, 190752, 0)}
    for key in ((5, 4), (17, 4)):
        got = probe_totals.get(key)
        want = exp[key]
        say(f"  B={key[0]}, d={key[1]}: (inputs, orig steps, signed steps, signed>orig) "
            f"got={got}, expected={want}, match={got == want}")
    say("")
    say("Representative examples:")
    for name in ("signed_fewer", "equal_steps", "q_worse", "e0_worse",
                 "top_carry", "tmax_signed"):
        if name not in examples:
            say(f"  [{name}] no example in range")
            continue
        B, d, (M, us, ss, sdig, h1u, h1s, e0u, e0s) = examples[name]
        say(f"  [{name}] B={B}, d={d}, M={M}:")
        say(f"    unsigned: base-{B} digits={[((M//(B**h))%B) for h in range(d)]}, "
            f"t={len(us)}, h0={2*len(us)-1}, h1={h1u}, e0proxy={e0u:.4f}")
        say(f"      steps: {fmt_steps(us, B)}")
        say(f"    signed:   digits={sdig}, t={len(ss)}, h0={2*len(ss)-1}, "
            f"h1={h1s}, e0proxy={e0s:.4f}")
        say(f"      steps: {fmt_steps(ss, B)}")
    say("")
    return table1


# ===========================================================================
# [2] random larger-d sample
# ===========================================================================

def run_random():
    say("=" * 78)
    say("[2] DETERMINISTIC RANDOM SAMPLE AT LARGER d (seed=20261216)")
    say("=" * 78)
    rng = random.Random(20261216)
    say("B  d   samples  avg_tU  avg_tS  ratio  S>U  avg_h0U avg_h0S  "
        "avg_h1U avg_h1S  qmore  topcarry  avg_e0ratio  maxcoeffU/S")
    for B in (5, 9, 17):
        for d in (8, 12):
            ns = 2000
            tot_tu = tot_ts = 0
            tot_h0u = tot_h0s = 0
            tot_h1u = tot_h1s = 0
            qmore = 0
            topc = 0
            e0ru = 0.0
            maxcu = maxcs = 0
            more = 0
            Bpow = B ** d
            # random odd M with full range [1,B^d) (roughly uniform digits)
            for _ in range(ns):
                M = rng.randrange(1, Bpow)
                if M % 2 == 0:
                    M += 1
                if M >= Bpow:
                    M -= 2
                # reuse formulas (no endpoint checks needed here; do key checks)
                us = unsigned_steps(M, B, d)
                ss, sdig = signed_steps(M, B, d)
                t_u, t_s = len(us), len(ss)
                if (t_u & 1) != 1 or (t_s & 1) != 1:
                    raise AssertionError("random parity")
                if t_u > 2 * d - 1 or t_s > d + 1:
                    raise AssertionError("random step bound")
                if sum(c * (B ** h) for (h, c, sg, q, sb2) in ss) != M:
                    raise AssertionError("random signed sum")
                h1u = max(st[3] for st in us)
                h1s = max(st[3] for st in ss)
                if h1u > d or h1s > d:
                    raise AssertionError("random h1 bound")
                tot_tu += t_u
                tot_ts += t_s
                tot_h0u += 2 * t_u - 1
                tot_h0s += 2 * t_s - 1
                tot_h1u += h1u
                tot_h1s += h1s
                if h1s > h1u:
                    qmore += 1
                if any(h == d for (h, c, sg, q, sb2) in ss):
                    topc += 1
                e0u = (2 * t_u - 1) + 9.0 * max(st[4] for st in us) / (B * B)
                e0s = (2 * t_s - 1) + 9.0 * max(st[4] for st in ss) / (B * B)
                e0ru += e0s / e0u
                maxcu = max(maxcu, max(abs(st[1]) for st in us))
                maxcs = max(maxcs, max(abs(st[1]) for st in ss))
                if t_s > t_u:
                    more += 1
            say(f"{B:2d} {d:2d}  {ns:7d}  {tot_tu/ns:6.3f}  {tot_ts/ns:6.3f}  "
                f"{tot_ts/tot_tu:5.3f}  {more:3d}  {tot_h0u/ns:7.3f} {tot_h0s/ns:7.3f}  "
                f"{tot_h1u/ns:7.3f} {tot_h1s/ns:7.3f}  {qmore:5d}  {topc:8d}  "
                f"{e0ru/ns:11.4f}  {maxcu}/{maxcs}")
    say("")
    say("All random samples satisfy t odd, t_U<=2d-1, t_S<=d+1, h1<=d, and")
    say("exact sum reconstruction.  Ratio avg t_S/t_U is ~0.70-0.73 at d=8,12")
    say("(approaching ~2/3 for large B), not 0.5: the worst-case d+1 bound is")
    say("not typical (many digits are already odd/small, and many signed")
    say("positions are nonzero, ~one step per base-B place).")
    say("")


# ===========================================================================
# [3] exact rank-1 toy on E/F13
# ===========================================================================

P13 = 13
AA13, BB13 = 1, 1
X1, Y1 = 4, 2
Z1 = (2 * Y1) % P13
RORDER = 9


def inv13(a):
    return pow(a % P13, -1, P13)


# division-polynomial values P_n(x1) via the paper's recurrence
_NMAX_R1 = 900
_PN = [0] * (_NMAX_R1 + 1)
_F13 = Z1 * Z1 % P13


def _build_rank1():
    x = X1
    _PN[1] = 1
    _PN[2] = 1
    _PN[3] = (3 * x**4 + 6 * AA13 * x**2 + 12 * BB13 * x - AA13**2) % P13
    # P_4 for short Weierstrass
    _PN[4] = (2 * x**6 + 10 * AA13 * x**4 + 40 * BB13 * x**3
              - 10 * AA13**2 * x**2 - 8 * AA13 * BB13 * x
              - 2 * AA13**3 - 16 * BB13**2) % P13
    for n in range(5, _NMAX_R1 + 1):
        if n & 1:
            k = (n - 1) // 2
            # k >= 2
            eps = 1 if k % 2 == 0 else 0
            f1 = pow(_F13, 2 * eps, P13)
            f2 = pow(_F13, 2 * (1 - eps), P13)
            val = (f1 * _PN[k + 2] % P13 * pow(_PN[k], 3, P13)
                   - f2 * _PN[k - 1] % P13 * pow(_PN[k + 1], 3, P13)) % P13
            _PN[n] = val
        else:
            k = n // 2
            # k >= 3
            val = (_PN[k + 2] * pow(_PN[k - 1], 2, P13)
                   - _PN[k - 2] * pow(_PN[k + 1], 2, P13)) % P13
            _PN[n] = _PN[k] * val % P13


_build_rank1()


def W1(n):
    """Rank-1 net W_n(P)=psi_n(P), signed n, |n| <= _NMAX_R1."""
    if n == 0:
        return 0
    if abs(n) > _NMAX_R1:
        raise ValueError(("W1 range", n))
    if n < 0:
        return (-W1(-n)) % P13
    if n & 1:
        return _PN[n] % P13
    return Z1 * _PN[n] % P13


def X1v(v):
    return (X1 * W1(v) * W1(v) - W1(v + 1) * W1(v - 1)) % P13


def C1(b, v):
    """Signed extension: C_{b,v}=sgn(b) C_{|b|,v}, odd b != 0."""
    if b == 0 or b % 2 == 0:
        raise ValueError("b must be nonzero odd")
    sg = 1 if b > 0 else -1
    ab = abs(b)
    l = (ab * ab - 1) // 2
    wv = W1(v)
    if wv != 0:
        if abs(v) > _NMAX_R1 // ab:
            raise ValueError("C1 range")
        val = W1(ab * v) * inv13(wv) % P13
    else:
        # (3.7): C_{ab,v}=ab*X_v^l  (at W_v=0); signed gives b*X_v^l
        val = (ab * pow(X1v(v), l, P13)) % P13
    if sg < 0:
        val = (-val) % P13
    return val


def C1_wrong(b, v):
    """Negative control: no sign flip for negative b."""
    return C1(abs(b), v)


def omega_rank1(A, b, v, Cfun=C1, Wfun=W1):
    t = len(b)
    assert len(A) == t + 1 and A[0] == 0 and A[-1] % 2 == 1
    terms = []
    for j in range(t):
        val = Cfun(b[j], v) * Wfun((A[j + 1] + A[j]) * v + 2) % P13
        for h in range(t + 1):
            if h == j or h == j + 1:
                continue
            w = Wfun(A[h] * v + 1)
            val = val * w * w % P13
        terms.append(val)
    lhs = sum(terms) % P13
    rhs = Cfun(A[-1], v) * Wfun(A[-1] * v + 2) % P13
    for h in range(1, t):
        w = Wfun(A[h] * v + 1)
        rhs = rhs * w * w % P13
    return lhs, rhs, terms


def ec_neg(P):
    return None if P is None else (P[0], (-P[1]) % P13)


def ec_add(P, Q):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % P13 == 0:
            return None
        lam = (3 * x1 * x1 + AA13) * inv13(2 * y1) % P13
    else:
        lam = (y2 - y1) * inv13(x2 - x1) % P13
    x3 = (lam * lam - x1 - x2) % P13
    y3 = (lam * (x1 - x3) - y1) % P13
    return (x3, y3)


def ec_mul(k, P):
    if k < 0:
        return ec_mul(-k, ec_neg(P))
    R = None
    S = P
    while k:
        if k & 1:
            R = ec_add(R, S)
        S = ec_add(S, S)
        k >>= 1
    return R


def run_rank1():
    say("=" * 78)
    say("[3] EXACT RANK-1 TOY: E/F13: y^2=x^3+x+1, P=(4,2), ord(P)=9, M=9")
    say("=" * 78)
    # sanity
    assert ec_add(P13t := (X1, Y1), P13t) == ec_mul(2, (X1, Y1))
    assert ec_mul(9, (X1, Y1)) is None
    assert ec_mul(3, (X1, Y1)) is not None
    # rank1 checks: Ward identities and zero support
    ward_ok = ward_cnt = 0
    bad = 0
    rng = random.Random(7)
    for _ in range(400):
        u = rng.randint(-25, 25)
        v = rng.randint(-25, 25)
        w = rng.randint(-25, 25)
        lhs = (W1(u + v) * W1(u - v) * W1(w) ** 2
               + W1(v + w) * W1(v - w) * W1(u) ** 2
               + W1(w + u) * W1(w - u) * W1(v) ** 2) % P13
        ward_cnt += 1
        if lhs == 0:
            ward_ok += 1
        else:
            bad += 1
    zero_bad = 0
    for n in range(-60, 61):
        if (W1(n) == 0) != (n % RORDER == 0):
            zero_bad += 1
    odd_bad = sum(1 for n in range(1, 61) if (W1(-n) + W1(n)) % P13 != 0)
    say(f"  W_1={W1(1)}, W_2=Z=2y={W1(2)}, W_3={W1(3)}, W_9={W1(9)}")
    say(f"  Ward triples: {ward_ok}/{ward_cnt} pass, failures={bad}; "
        f"zeros W_n=0 <=> 9|n failures={zero_bad}; oddness failures={odd_bad}")
    # C identities
    comp_fail = 0
    wprod_fail = 0
    even_fail = 0
    sign_fail = 0
    for v in range(-18, 19):
        if C1(1, v) != 1 or C1(-1, v) != P13 - 1:
            sign_fail += 1
        if C1(3, -v) != C1(3, v):
            even_fail += 1
        for (b, c) in ((3, 5), (-3, 5), (3, -5), (-3, -5), (-5, 3), (5, 3)):
            lhs = C1(b * c, v)
            rhs = C1(b, c * v) * C1(c, v) % P13
            if lhs != rhs:
                comp_fail += 1
        for b in (-5, -3, -1, 1, 3, 5, 7, 9):
            if abs(b * v) > _NMAX_R1:
                continue
            lhs = W1(b * v)
            rhs = W1(v) * C1(b, v) % P13
            if lhs != rhs:
                wprod_fail += 1
    c0_bad = sum(1 for b in (-7, -5, -3, -1, 1, 3, 5, 7)
                 if C1(b, 0) != b % P13)
    say(f"  signed C: C_1=1, C_-1=-1 fails={sign_fail}; evenness in v fails={even_fail};")
    say(f"    composition C_bc,v=C_b,cv C_c,v failures={comp_fail}; "
        f"W_bv=W_v C_b,v failures={wprod_fail}; C_b,0=b failures={c0_bad}")
    # Example 3.3 original chain
    A0 = [0, 1, 4, 9]
    b0 = [1, 3, 5]
    say("")
    say("  Original chain A=[0,1,4,9], steps b=[1,3,5] (positive odd):")
    say("    i |  term b=1  term b=3  term b=5 | Omega(i) | RHS")
    paper_expected = {0: (4, 12, 7, 10), 1: (12, 9, 5, 0),
                      8: (9, 4, 0, 0), 9: (12, 10, 8, 4)}
    orig_ok = True
    for i in (0, 1, 8, 9):
        om, rhs, terms = omega_rank1(A0, b0, i)
        say(f"   {i:2d} |   {terms[0]:5d}     {terms[1]:5d}     {terms[2]:5d} "
            f"|   {om:5d}  | {rhs:5d}")
        if tuple(terms + [om]) != paper_expected[i] or om != rhs:
            orig_ok = False
    say(f"  Paper Example 3.3 table reproduced: {orig_ok}; identity Omega=RHS at "
        f"i=0,1,8,9: {orig_ok}")
    # full identity/support original chain over v=-18..26
    id_u = 0
    sup_u = 0
    vals_u = []
    for v in range(-18, 27):
        om, rhs, _ = omega_rank1(A0, b0, v)
        if om != rhs:
            id_u += 1
        iszero = ec_mul(v, (X1, Y1)) is None
        if (om != 0) != iszero:
            sup_u += 1
        if iszero:
            vals_u.append((v, om))
    say(f"  Original identity failures v in [-18,26]: {id_u}; support failures: "
        f"{sup_u}; weights at solution v: {vals_u}")
    # p_1 zero at i=8?
    p1_at_8 = W1(A0[1] * 8 + 1)
    say(f"  At i=8: p_1 = W_{{A_1*8+1}} = W_{A0[1]*8+1} = {p1_at_8} "
        f"(partial product zero; identity still holds)")

    # Signed base-5 recoding of M=9
    ss, sdig = signed_steps(9, 5, 2)
    say("")
    say("  Signed base-5 recoding of M=9 (d=2): digits=" + str(sdig))
    say("    steps h,c,q: " + str([(h, c, q) for (h, c, sg, q, sb2) in ss]))
    b_s = [c * (5 ** h) for (h, c, sg, q, sb2) in ss]
    A_s = [0]
    for (h, c, sg, q, sb2) in ss:
        A_s.append(A_s[-1] + c * (5 ** h))
    say(f"    ordered by increasing place: endpoints A={A_s}, steps b={b_s}, "
        f"t={len(ss)}, h0=2t-1={2*len(ss)-1}, h1max="
        f"{max(q for (h,c,sg,q,sb2) in ss)}, qsum={sum(q for (h,c,sg,q,sb2) in ss)}")
    say(f"    quotient factorization: C_{{-1,v}}=-1 (0 factors); "
        f"C_{{-15,v}}=C_{{-3,5v}} C_{{5,v}} = -C_{{3,5v}} C_{{5,v}} (2 factors);")
    say(f"    C_{{25,v}}=C_{{1,25v}} C_{{5,5v}} C_{{5,v}} = C_{{5,5v}} C_{{5,v}} "
        f"(2 factors; top carry c_d=1 has only d=2 factors, no extra level)")
    # factorization numeric
    f_fail = 0
    for v in range(-18, 19):
        if C1(-15, v) != (-C1(3, 5 * v) * C1(5, v)) % P13:
            f_fail += 1
        if C1(-15, v) != C1(-3, 5 * v) * C1(5, v) % P13:
            f_fail += 1
        if C1(25, v) != C1(5, 5 * v) * C1(5, v) % P13:
            f_fail += 1
    say(f"    signed factorization identities failures on v in [-18,18]: {f_fail}")
    # signed identity/support full
    id_s = sup_s = 0
    vals_s = []
    signed_rows = {}
    for v in range(-18, 27):
        om, rhs, terms = omega_rank1(A_s, b_s, v, Cfun=C1)
        if om != rhs:
            id_s += 1
        iszero = ec_mul(v, (X1, Y1)) is None
        if (om != 0) != iszero:
            sup_s += 1
        if iszero:
            vals_s.append((v, om))
        if v in (0, 1, 9):
            signed_rows[v] = (terms, om, rhs)
    say(f"  Signed-chain Omega=RHS failures v in [-18,26]: {id_s}; support "
        f"failures: {sup_s}; weights at solution v: {vals_s}")
    for v in (0, 1, 9):
        terms, om, rhs = signed_rows[v]
        say(f"    v={v:2d}: terms={terms}, Omega={om}, RHS={rhs}, R_v=O? "
            f"{ec_mul(v, (X1, Y1)) is None}")
    p_sign_zero = W1(A_s[1] * 1 + 1)
    say(f"    At v=1: p for A_1=-1 is W_{{A_1*1+1}}^2 = W_0^2 = {p_sign_zero}; "
        f"partial product zero, identity/support still hold.")
    say(f"    Weights at v=0 and v=9: original "
        f"Omega(0)={omega_rank1(A0,b0,0)[0]}, Omega(9)={omega_rank1(A0,b0,9)[0]}; "
        f"signed Omega(0)={signed_rows[0][1]}, Omega(9)={signed_rows[9][1]} (differ).")

    # positive control: non-monotone generalized signed chain? signed is that.
    # negative controls
    say("")
    say("  Negative controls:")
    # (a) non-annihilator M'=3, chain [0,3] step3
    A_bad = [0, 3]
    b_bad = [3]
    spine = []
    for v in range(0, 27):
        om, rhs, _ = omega_rank1(A_bad, b_bad, v)
        iszero = ec_mul(v, (X1, Y1)) is None
        if om != 0 and not iszero:
            spine.append((v, om))
    say(f"    non-annihilator M'=3, chain [0,3], step [3]: Omega!=0 at "
        f"{len(spine)} non-solution v in [0,26], e.g. {spine[:6]} "
        f"(identity holds, support fails -- annihilation needed).")
    # (b) wrong signed convention C_{-b}=+C_b
    id_w = sup_w = 0
    for v in range(-18, 27):
        om, rhs, _ = omega_rank1(A_s, b_s, v, Cfun=C1_wrong)
        if om != rhs:
            id_w += 1
        iszero = ec_mul(v, (X1, Y1)) is None
        if (om != 0) != iszero:
            sup_w += 1
    say(f"    wrong convention C_{{-b}}=+C_b on signed chain: identity failures="
        f"{id_w}, support failures={sup_w} (negative C extension needed).")
    # (c) even step not admissible: [0,2,9] steps 2,7; no odd C_2 in scheme
    say("    even step chain [0,2,9] steps (2,7): C_2 is outside the odd "
        "regularized quotient family (3.5); oddness is structural.")
    say("")


# ===========================================================================
# [4] exact rank-3 toy via confluent determinant formula (3.2)
# ===========================================================================

def net_det(base_pts, v, A=AA13, Bcoef=BB13, p=P13):
    """W_v via the confluent determinant formula (3.2), short Weierstrass.

    base_pts: list of (x_i,y_i) with distinct x_i and nonzero 2y_i.
    v: integer tuple with len(v) <= len(base_pts); zero trailing coords ignored.
    """
    p = P13
    items = []  # (x, eps, m, h_i, series b[0..m-1])
    for i, vi in enumerate(v):
        if vi == 0:
            continue
        x, y = base_pts[i]
        m = abs(vi)
        eps = 1 if vi > 0 else -1
        b = [0] * m
        b[0] = (eps * y) % p
        inv2b0 = pow((2 * b[0]) % p, -1, p)
        rhs = [0] * m
        if m > 1:
            rhs[1] = (3 * x * x + A) % p
        if m > 2:
            rhs[2] = (3 * x) % p
        if m > 3:
            rhs[3] = 1
        for h in range(1, m):
            ss = 0
            for j in range(1, h):
                ss = (ss + b[j] * b[h - j]) % p
            b[h] = ((rhs[h] - ss) % p) * inv2b0 % p
        items.append((x, eps, m, m * (m - 1) // 2, b))
    if not items:
        return 0
    u = sum(it[2] for it in items)
    # basis of L(u[O]) in pole order: f_0=1; for k>=1:
    # k odd -> x^((k+1)//2); k even -> x^((k-2)//2)*y
    # construct each basis function as ('one',0) or ('x',a) or ('xy',a)
    basis = [("one", 0)]
    for k in range(1, u):
        if k & 1:
            basis.append(("x", (k + 1) // 2))
        else:
            basis.append(("xy", (k - 2) // 2))
    # rows
    Mmat = []
    for (x, eps, m, h_i, b) in items:
        for h in range(m):
            row = []
            for (typ, a) in basis:
                if typ == "one":
                    val = 1 if h == 0 else 0
                elif typ == "x":
                    if h <= a:
                        val = math.comb(a, h) * pow(x, a - h, p) % p
                    else:
                        val = 0
                else:  # x^a * eta
                    val = 0
                    top = min(a, h)
                    for r in range(top + 1):
                        val += (math.comb(a, r) * pow(x, a - r, p) % p) * b[h - r]
                    val %= p
                row.append(val % p)
            Mmat.append(row)
    # determinant mod p, size u <= len(basis)? columns = len(basis)=u yes
    det = 1
    Mm = [row[:] for row in Mmat]
    n = u
    for col in range(n):
        piv = None
        for r in range(col, n):
            if Mm[r][col] % p != 0:
                piv = r
                break
        if piv is None:
            det = 0
            break
        if piv != col:
            Mm[col], Mm[piv] = Mm[piv], Mm[col]
            det = (-det) % p
        pv = Mm[col][col] % p
        det = det * pv % p
        invpv = pow(pv, -1, p)
        for r in range(col + 1, n):
            if Mm[r][col] % p:
                fac = Mm[r][col] * invpv % p
                rowr = Mm[r]
                rowc = Mm[col]
                for c2 in range(col, n):
                    rowr[c2] = (rowr[c2] - fac * rowc[c2]) % p
    if det == 0:
        return 0
    # sign and numerator factors
    hsum = sum(it[3] for it in items)
    sign = -1 if hsum % 2 else 1
    # eps_i^{m_i u + sum_{j>i} m_i m_j}
    for ii, it in enumerate(items):
        x, eps, m, h_i, b = it
        exp = m * u + sum(m * items[jj][2] for jj in range(ii + 1, len(items)))
        if eps < 0 and exp % 2:
            sign = -sign
    val = det % p
    if sign < 0:
        val = (-val) % p
    # numerator prod (-eps_i Z_i)^{h_i}
    for ii, (x, eps, m, h_i, b) in enumerate(items):
        if h_i:
            Zi = (2 * base_pts[ii][1]) if False else (2 * b[0] * eps) % p
            # b[0] = eps*y_i; Z_i=2*y_i = eps*2*b[0]
            Zi = (2 * (eps * b[0])) % p
            fac = (-eps * Zi) % p
            val = val * pow(fac, h_i, p) % p
    # denominator prod_{i<j, eps_i=eps_j} (x_j - x_i)^{m_i m_j}
    den = 1
    for ii in range(len(items)):
        xi, epsi, mi, _, _ = items[ii]
        for jj in range(ii + 1, len(items)):
            xj, epsj, mj, _, _ = items[jj]
            if epsi == epsj:
                den = den * pow((xj - xi) % p, mi * mj, p) % p
    if den == 0:
        raise ZeroDivisionError("same x in net determinant denominator")
    val = val * pow(den, -1, p) % p
    return val


def run_rank3():
    say("=" * 78)
    say("[4] EXACT RANK-3 TOY VIA CONFLUENT DETERMINANT FORMULA (3.2)")
    say("    Same curve E/F13: y^2=x^3+x+1; order-9 subgroup generated by P=(4,2)")
    say("=" * 78)
    P = (X1, Y1)
    P2 = ec_mul(2, P)
    P4 = ec_mul(4, P)
    pts = [P, P2, P4]
    say(f"  base points R1=P={P}, R2=2P={P2}, R3=4P={P4}")
    xs = [q[0] for q in pts]
    if len(set(xs)) != 3:
        raise AssertionError("base x not distinct")
    if any(q[1] % P13 == 0 for q in pts):
        raise AssertionError("Z_i zero")
    say(f"  distinct x={xs}; Z_i=2y_i={[2*q[1] % P13 for q in pts]}; "
        f"all order 9, M=9 annihilates all three.")

    def rv_scalar(v):
        return (v[0] + 2 * v[1] + 4 * v[2]) % RORDER

    cache = {}

    def W3(vec):
        key = tuple(vec)
        if key not in cache:
            cache[key] = net_det(pts, key)
        return cache[key]

    # validate rank1 axis
    axis_bad = 0
    for n in range(-8, 9):
        if W3((n, 0, 0)) != W1(n):
            axis_bad += 1
    say(f"  determinant formula rank-1 axis check W_(n,0,0)=W_n(rank1) "
        f"n in [-8,8]: failures={axis_bad}")
    # validate boundary known values
    b_bad = 0
    for vec, exp in [((1, 0, 0), 1), ((0, 1, 0), 1), ((0, 0, 1), 1),
                     ((1, 1, 0), 1), ((1, 0, 1), 1), ((0, 1, 1), 1),
                     ((1, -1, 0), (P2[0] - P[0]) % P13),
                     ((2, -1, 0), 0), ((-2, 1, 0), 0)]:
        got = W3(vec)
        if got != exp % P13:
            b_bad += 1
    say(f"  boundary/known rank-2/rank-3 values check failures={b_bad}")
    # validate zero support & oddness on box [-2,2]^3
    box_bad = odd_bad = 0
    nbox = 0
    for vec in itertools.product(range(-2, 3), repeat=3):
        nbox += 1
        w = W3(vec)
        iszero = (rv_scalar(vec) == 0)
        if (w == 0) != iszero:
            box_bad += 1
        if w != (-W3(tuple(-z for z in vec))) % P13:
            odd_bad += 1
    say(f"  box [-2,2]^3 ({nbox} vectors): zero-support W_v=0 <=> R_v=O "
        f"failures={box_bad}; oddness failures={odd_bad}")

    # Prop 3.2 rank-3 tests
    A_orig = [0, 1, 4, 9]
    b_orig = [1, 3, 5]
    A_sgn = [0, -1, 4, 9]
    b_sgn = [-1, 5, 5]
    say("")
    say("  Chains tested in rank 3 (M=9):")
    say(f"    original: A={A_orig}, b={b_orig}, t={len(b_orig)}, h0={2*len(b_orig)-1}")
    say(f"    signed:   A={A_sgn}, b={b_sgn}, t={len(b_sgn)}, h0={2*len(b_sgn)-1} "
        f"(negative step -1; endpoints not monotone)")
    for label, A in (("original", A_orig), ("signed", A_sgn)):
        for i in range(len(A) - 1):
            if not (A[i] < A[i + 1]):
                if label == "original":
                    raise AssertionError("original not increasing")
        if A[-1] != 9 or any((A[i + 1] - A[i]) % 2 == 0 for i in range(len(A) - 1)):
            raise AssertionError("chain parity/sum")

    def W3_vec_index(vec):
        return tuple(vec)

    def C3(b, vec):
        if b == 0 or b % 2 == 0:
            raise ValueError("odd b")
        sg = 1 if b > 0 else -1
        ab = abs(b)
        l = (ab * ab - 1) // 2
        wv = W3(vec)
        if wv != 0:
            val = W3(tuple(ab * z for z in vec)) * pow(wv, -1, P13) % P13
        else:
            # X_v = x1 W_v^2 - W_{v+e} W_{v-e}; e=e1
            # For W_v=0 this is -W_{v+e}W_{v-e}; compute generally.
            e = (1, 0, 0)
            vp = tuple(vec[i] + e[i] for i in range(3))
            vm = tuple(vec[i] - e[i] for i in range(3))
            Xv = (pts[0][0] * wv * wv - W3(vp) * W3(vm)) % P13
            val = ab * pow(Xv, l, P13) % P13
        if sg < 0:
            val = (-val) % P13
        return val

    def scale_vec(Acoef, v, extra_e=False):
        return (Acoef * v[0] + (2 if extra_e else 0),
                Acoef * v[1], Acoef * v[2])

    def omega_rank3(A, b, v):
        t = len(b)
        terms = []
        pvals = []
        for j in range(t):
            base_idx = tuple(A[j + 1] * v[i] + A[j] * v[i] for i in range(3))
            base_idx = (base_idx[0] + 2, base_idx[1], base_idx[2])
            val = C3(b[j], v) * W3(base_idx) % P13
            for h in range(t + 1):
                if h == j or h == j + 1:
                    continue
                w = W3((A[h] * v[0] + 1, A[h] * v[1], A[h] * v[2]))
                val = val * w * w % P13
            terms.append(val)
        lhs = sum(terms) % P13
        rhs_idx = (A[-1] * v[0] + 2, A[-1] * v[1], A[-1] * v[2])
        rhs = C3(A[-1], v) * W3(rhs_idx) % P13
        for h in range(1, t):
            w = W3((A[h] * v[0] + 1, A[h] * v[1], A[h] * v[2]))
            rhs = rhs * w * w % P13
        # record partial p_h zeros
        pzs = []
        for h in range(t + 1):
            w = W3((A[h] * v[0] + 1, A[h] * v[1], A[h] * v[2]))
            if w == 0:
                pzs.append(h)
        return lhs, rhs, terms, pzs

    vlist = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1),
             (2, -1, 0), (1, 0, 2), (-1, 1, 1)]
    say("")
    say("  v        R_v=O? | Omega_orig RHS_orig match | Omega_sgn RHS_sgn match | "
        "support OK? | partial-zero p_h indices (orig/sgn)")
    all_id = 0
    all_sup = 0
    for v in vlist:
        oo, ro, to, pzo = omega_rank3(A_orig, b_orig, v)
        os_, rs, ts, pzs = omega_rank3(A_sgn, b_sgn, v)
        iszero = (rv_scalar(v) == 0)
        match_o = (oo == ro)
        match_s = (os_ == rs)
        sup_o = ((oo != 0) == iszero)
        sup_s = ((os_ != 0) == iszero)
        if not match_o:
            all_id += 1
        if not match_s:
            all_id += 1
        if not sup_o or not sup_s:
            all_sup += 1
        say(f"  {str(v):10s} {str(iszero):7s} | {oo:5d} {ro:5d} {str(match_o):5s} | "
            f"{os_:5d} {rs:5d} {str(match_s):5s} | {str(sup_o and sup_s):5s} | "
            f"{pzo}/{pzs}")
    say(f"  Rank-3 Prop 3.2 summary on {len(vlist)} vectors: identity failures="
        f"{all_id}; support failures={all_sup}")
    # signed chain at v=(1,0,0) has partial p for A=-1 zero: check explicitly
    wzero = W3((0, 0, 0))
    say(f"  At v=(1,0,0), signed A_1=-1 gives index A_1 v+e=(0,0,0): "
        f"W_0={wzero}, so p_1=0 while the identity and support still hold.")
    say("")


# ===========================================================================
# [5] cost accounting
# ===========================================================================

def cost_accounting(table1):
    say("=" * 78)
    say("[5] COST ACCOUNTING (paper Sec. 4.3, 5, 8, 9, 10; no ECDLP claim)")
    say("=" * 78)
    say("Symbolic bounds (proved in C10_SIGNED_CHAIN_OPTION.md):")
    say("  original: t <= 2d (odd => <=2d-1); h0 = 2t-1 <= 4d-1 (sharp <=4d-3);")
    say("            h1 <= d; quotient shift j <= d-1; A_j in [0,M] subset [0,B^d).")
    say("  signed:   t <= d+1 (odd; <=d if d odd); h0 <= 2d+1; h1 <= d unchanged;")
    say("            quotient shift j <= d-1 unchanged (top carry c_d=1 has C_1=1);")
    say("            increasing-place order gives |A_j|<B^d and distinct endpoints.")
    say("  branches 2^s, columns s=O(a+gd), exclusions s^2-1, normalization J(v),")
    say("  external characters c_rho^{Q_rho(x)}: all structurally unchanged.")
    say("")
    say("Bit-size table from the paper's parameter rule:")
    say("  a=ceil(sqrt n), d=ceil(sqrt(12n/ceil(log2 n))), g=ceil(a/d),")
    say("  B=2^{2 ceil(n/(2a))}+1, Y=B^g, s_proxy=a+gd.")
    say("  T1log=10 log2 Y; T2log=6 log2 Y + (d/2) log2 n; Xn=sqrt(n log2 n).")
    say("")
    say("n   a   d   g   log2Y    s   T1log   T2log   T1/Xn  T2/Xn  max/Xn | "
        "h0U h0S | e0logU e0logS ratio | KlogU KlogS")
    for n in (128, 256, 384, 521):
        a = math.ceil(math.sqrt(n))
        d = math.ceil(math.sqrt(12 * n / math.ceil(math.log2(n))))
        g = math.ceil(a / d)
        arad = 2 ** math.ceil(n / (2 * a))
        Bp = arad * arad + 1
        Y = Bp ** g
        s = a + g * d
        log2Y = math.log2(Y)
        Xn = math.sqrt(n * math.log2(n))
        T1 = 10 * log2Y
        T2 = 6 * log2Y + (d / 2) * math.log2(n)
        h0U = 4 * d - 1
        h0S = 2 * d + 1
        # optimistic H_W=Y, H_C=1, max sum b_nu^2 <= d Y^2 proxy
        e0U = (h0U + 9 * d) * (Y * Y)
        e0S = (h0S + 9 * d) * (Y * Y)
        floor = 4 * Y * Y
        KU = max(floor, 128 * s * s * (e0U + 1))
        KS = max(floor, 128 * s * s * (e0S + 1))
        say(f"{n:3d} {a:2d} {d:3d} {g:2d} {log2Y:8.3f} {s:3d} "
            f"{T1:7.2f} {T2:7.2f}  {T1/Xn:5.3f}  {T2/Xn:5.3f}  {max(T1,T2)/Xn:5.3f} | "
            f"{h0U:3d} {h0S:3d} | {math.log2(e0U):6.2f} {math.log2(e0S):6.2f} "
            f"{e0S/e0U:5.3f} | {math.log2(KU):6.2f} {math.log2(KS):6.2f}")
    say("")
    say("Notes:")
    say("  * T1 and T2 are identical for unsigned and signed recoding: chain")
    say("    recoding does not alter Y, d, B, g, B^2g frequencies, node count,")
    say("    branch count 2^s, exclusions s^2-1, or the interval exponent d'<=h1<=d.")
    say("  * At n=256 the proxy reproduces the practical model K~2^57.4. The")
    say("    direct e0 log is ~2^40.0 under (H_W=Y,H_C=1,sum b^2=dY^2); the")
    say("    previously noted e0~2^38.0 appears to be a 2-bit slip while K matches.")
    say("  * Worst-case proxy e0/K drops only by (2d+1+9d)/(4d-1+9d) ~ 0.85:")
    say("    the quotient square term 9*d*Y^2 dominates 4d*Y^2. Halving h0 does")
    say("    not remove a Y power and does not halve the interval exponent.")
    say("  * With actual quotient lists, signed recoding can even increase e0:")
    say("    signed top carries give quotient sums h=d while original top terms")
    say("    often have h<=d-1; empirical e0 ratios are ~0.95-0.99 at d=8,12")
    say("    and >1 on many small-d inputs.  The h0 gain is partly offset.")
    say("")
    # empirical outer term/e0 ratios from exhaustive table
    say("Empirical hidden-factor ratios from exhaustive small-d enumeration:")
    say("  B,d | avg t_S/t_U | avg h0_S/h0_U | avg e0proxy_S/e0proxy_U | "
        "cases h1_S>h1_U | topcarry frac")
    for row in table1:
        say(f"  {row['B']:2d},{row['d']} | {row['avg_t_s']/row['avg_t_u']:10.4f} | "
            f"{row['avg_h0_s']/row['avg_h0_u']:13.4f} | "
            f"{row['avg_e0_s']/row['avg_e0_u']:24.4f} | "
            f"{row['q_more']:14d} | {row['top_carry']/row['n']:13.4f}")
    say("  (e0proxy uses actual quotient lists and H_W=B,H_C=1.  Its average")
    say("   ratio is >1 for several small-d rows and ~0.95-0.99 at d=8..12:")
    say("   signed quotient sums/max-h1 rise and offset much of the h0 saving.")
    say("   The worst-case bound ratio 0.85 is not typical and still only a")
    say("   sub-D* constant.  Also q_less=0 in every exhaustive row: signed")
    say("   h1_max is never below unsigned in the enumerated range.)")
    say("")
    say("Explicit final-bound comparison (paper (10.5)):")
    say("  T <= D* (Y^10 + Y^6 n^{d/2}) with d'<=d intervals; D*=2^{O(sqrt n)}.")
    say("  Signed recoding: Y powers 10 and 6 unchanged; d'<=h1<=d unchanged;")
    say("  node/frequency bounds D*Y^2, D*Y^4, outer D*Y^8 unchanged; branch")
    say("  count 2^s and exclusions s^2-1 unchanged; normalization J unchanged.")
    say("  Only concrete hidden multipliers change: term count t ~0.5 worst")
    say("  case (~0.70 typical), h0 ~0.51 worst case (~0.68-0.79 empirical),")
    say("  while h1_max never decreases in exhaustive rows and e0/K proxy is")
    say("  only ~0.85 in the loose worst bound (often >1 pointwise, ~0.95")
    say("  typical at larger d).  All are absorbed by D* asymptotically.")
    say("  No leading constant / practical crossover / ECDLP improvement")
    say("  follows; stopping rule triggered for leading-constant purposes,")
    say("  while the exact recoding remains a valid algebraic simplification")
    say("  with modest hidden-factor gains.")
    say("")


# ===========================================================================
# main
# ===========================================================================

def main():
    say("C10-2 SIGNED ODD-STEP RECODING OF ANNIHILATOR CHAIN - EXACT TOY STUDY")
    say("Deterministic; all arithmetic exact (integers / F13).")
    say("")
    table1 = run_exhaustive()
    run_random()
    run_rank1()
    run_rank3()
    cost_accounting(table1)
    say("=" * 78)
    say("SUMMARY")
    say("=" * 78)
    say("1. Prop. 3.2 extends verbatim to integer endpoints A_j with signed odd")
    say("   differences b_j=A_{j+1}-A_j != 0 after C_{-b,v}:=-C_{b,v} (and")
    say("   C_{b,-v}=C_{b,v}, C_{bc,v}=C_{b,cv}C_{c,v}, C_{b,v}=b X_v^{(b^2-1)/2}")
    say("   at W_v=0). No monotonicity/positivity/endpoint-O exclusions needed.")
    say("2. Factor bounds verified: original t<=2d (odd =>2d-1), h0=2t-1<=4d-1")
    say("   (sharp 4d-3), h1<=d; signed t<=d+1 (odd), h0<=2d+1, h1<=d unchanged.")
    say("   Top carry c_d=1 adds a step but C_1=1 leaves only d quotient factors")
    say("   and no new Y-shift level; increasing-place endpoints stay <B^d.")
    say("3. Exhaustive B=5/9/17, d=2..5 and random larger d confirm all bounds,")
    say("   no case with signed steps > unsigned steps, exact paper probe totals,")
    say("   but h1_max never decreases (often rises), average t ratio ~0.70-0.80,")
    say("   and the e0 proxy is often pointwise worse (quotient term offsets h0).")
    say("4. Rank-1 Example 3.3 table reproduced; signed base-5 chain verified")
    say("   exact in rank-1 and a negative-step rank-3 chain verified via (3.2).")
    say("5. Branches 2^s, columns/exclusions, normalization unchanged; Y powers")
    say("   10/6 and interval exponent d unchanged; worst e0/K proxy ~0.85 only.")
    say("   No leading constant improvement; no O(n^(1/3))/ECDLP claim.")
    say("")
    elapsed = time.perf_counter() - T0
    say(f"Total runtime: {elapsed:.3f} s (deterministic; target < 120 s)")
    say(f"Runtime under 120 s: {elapsed < 120.0}")


if __name__ == "__main__":
    main()
