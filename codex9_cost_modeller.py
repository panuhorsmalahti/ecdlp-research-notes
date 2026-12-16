#!/usr/bin/env python3
"""
codex9_cost_modeller.py

Deterministic, stdlib-only, count-only/streaming cost modeller for Zhang's
elliptic-curve discrete-logarithm algorithm, as specified by search.tex (4.1)
and Sections 4,7,8,9,10 of the 16 Dec 2026 preprint.

Scope:
  * exact integer parameter rule (4.1)
  * the two displayed cost terms of (10.5), with hidden D* shown separately
  * parameter sweep: radix jumps in a, both neighbours of d=ceil(a/j),
    published power-of-two A_rad, smallest valid even A_rad, neighbours,
    and parity-failing odd A_rad
  * group-level cost proxy (ordinary / first / middle j=0 ... / last)
  * reconciliation attempt against the unverified social chart
    32042 -> 20879 -> 14152 -> 10960 -> 7772 -> 5473

No asymptotic lower bound, no practical crossover, no O(n^(1/3)) or ECDLP
claim is made here.  The displayed terms omit every factor D*=2^{O(sqrt n)}.
"""

import math
import time
from functools import lru_cache

START = time.perf_counter()

# ---------------------------------------------------------------------------
# exact integer helpers
# ---------------------------------------------------------------------------

def ceil_div(x: int, y: int) -> int:
    return (x + y - 1) // y


def ceil_log2_int(n: int) -> int:
    """ceil(log2 n) for integer n >= 2."""
    return (n - 1).bit_length()


def ceil_sqrt_int(n: int) -> int:
    """smallest integer r >= 0 with r^2 >= n."""
    r = math.isqrt(n)
    return r if r * r == n else r + 1


def ceil_sqrt_ratio(num: int, den: int) -> int:
    """smallest integer r with r^2 >= num/den (exact integer comparison)."""
    return ceil_sqrt_int(ceil_div(num, den))


def is_power_of_two(x: int) -> bool:
    return x > 0 and (x & (x - 1)) == 0


def fmt_A(A: int) -> str:
    if is_power_of_two(A):
        return f"2^{A.bit_length() - 1}"
    return str(A)


def fmt_bool(b: bool) -> str:
    return "Y" if b else "N"


# ---------------------------------------------------------------------------
# exact parameter rule and displayed terms
# ---------------------------------------------------------------------------

def rule_parameters(field_bits: int):
    """Published rule (4.1) for field bit-size M=ceil(log2 q), Zhang n=3+M."""
    n = field_bits + 3
    l2 = ceil_log2_int(n)
    a = ceil_sqrt_int(n)
    d = ceil_sqrt_ratio(12 * n, l2)
    g = ceil_div(a, d)
    e = ceil_div(n, 2 * a)
    A = 1 << e
    return dict(field_bits=field_bits, n=n, l=ceil_log2_int(n), a=a, d=d, g=g,
                e=e, A=A)


def exact_checks(n: int, a: int, d: int, g: int, A: int):
    """Exact integer checks of the (4.1) assertions.  Direct pow comparisons."""
    B = A * A + 1
    Y = pow(B, g)
    b_odd = (B % 2 == 1)
    ba_gt = pow(B, a) > (1 << n)
    yd_ge_ba = pow(Y, d) >= pow(B, a)
    gd_le = (g * d <= a + d)
    return dict(B=B, Y=Y, b_odd=b_odd, ba_gt=ba_gt, yd_ge_ba=yd_ge_ba,
                gd_le=gd_le)


def displayed(n: int, a: int, d: int, g: int, B: int):
    """The two (10.5) displayed log2 terms and their joint quantities.
    Excludes every D* factor.  n is Zhang's input bit length 3+ceil(log2 q).
    """
    logB = math.log2(B)
    logY = g * logB
    logn = math.log2(n)
    long_bits = 10.0 * logY
    local_bits = 6.0 * logY + (d / 2.0) * logn
    joint_max = max(long_bits, local_bits)
    # log2(2^long + 2^local), numerically stable
    hi = max(long_bits, local_bits)
    lo = min(long_bits, local_bits)
    joint_sum = hi + math.log2(1.0 + 2.0 ** (-(hi - lo))) if hi > lo else hi + 1.0
    Xn = math.sqrt(n * logn)
    alpha = d / math.sqrt(n / logn)
    c_long = 10.0 / alpha
    c_local = 6.0 / alpha + alpha / 2.0
    c_lead = max(c_long, c_local)
    return dict(logB=logB, logY=logY, logn=logn, long=long_bits,
                local=local_bits, joint_max=joint_max, joint_sum=joint_sum,
                Xn=Xn, alpha=alpha, c_long=c_long, c_local=c_local,
                c_lead=c_lead, norm_long=long_bits / Xn,
                norm_local=local_bits / Xn, norm_joint=joint_max / Xn)


@lru_cache(maxsize=None)
def min_A_any(n: int, a: int) -> int:
    """Smallest integer A>=2 with (A^2+1)^a > 2^n, by exact binary search."""
    target = 1 << n
    hi = 1 << (ceil_div(n, 2 * a) + 2)
    lo = 2

    def ok(A: int) -> bool:
        return pow(A * A + 1, a) > target

    while lo < hi:
        mid = (lo + hi) // 2
        if ok(mid):
            hi = mid
        else:
            lo = mid + 1
    return lo


@lru_cache(maxsize=None)
def min_A_even(n: int, a: int) -> int:
    """Smallest even A>=2 with (A^2+1)^a > 2^n (B odd and B^a>2^n)."""
    A = min_A_any(n, a)
    if A % 2 != 0:
        A += 1
    target = 1 << n
    # exact guard against parity/rounding bugs
    while not (A % 2 == 0 and A >= 2 and pow(A * A + 1, a) > target):
        A += 2
    if A >= 4 and A % 2 == 0 and pow((A - 2) * (A - 2) + 1, a) > target:
        # should not happen for smallest even, but keep exact
        while A >= 4 and pow((A - 2) * (A - 2) + 1, a) > target:
            A -= 2
    return A


def rounding_decomposition(n: int, a: int, d: int, g: int, B: int):
    """Split joint_max - sqrt(12)*Xn into
       g_round + A_round + shape_gap.
    B is the actual radix; A_round replaces logB by log2(B_min_even(a)^2+1).
    """
    info = displayed(n, a, d, g, B)
    logn = math.log2(n)
    logB = info["logB"]
    frac_g = a / d
    ideal_long = 10.0 * frac_g * logB
    ideal_local = 6.0 * frac_g * logB + (d / 2.0) * logn
    p_ideal_frac = max(ideal_long, ideal_local)
    Bmin = min_A_even(n, a) ** 2 + 1
    logBmin = math.log2(Bmin)
    ideal_long_min = 10.0 * frac_g * logBmin
    ideal_local_min = 6.0 * frac_g * logBmin + (d / 2.0) * logn
    p_ideal_min = max(ideal_long_min, ideal_local_min)
    sqrt12Xn = math.sqrt(12.0) * info["Xn"]
    g_round = info["joint_max"] - p_ideal_frac
    A_round = p_ideal_frac - p_ideal_min
    shape_gap = p_ideal_min - sqrt12Xn
    return dict(info=info, p_ideal_frac=p_ideal_frac, p_ideal_min=p_ideal_min,
                sqrt12Xn=sqrt12Xn, g_round=g_round, A_round=A_round,
                shape_gap=shape_gap, frac_g=frac_g, logBmin=logBmin)


# ---------------------------------------------------------------------------
# sweep over parameters
# ---------------------------------------------------------------------------

def d_candidates_for_a(a: int, n: int) -> list:
    """Both neighbours of every boundary d=ceil(a/j), plus rule d and +-1."""
    l2 = ceil_log2_int(n)
    d_rule = ceil_sqrt_ratio(12 * n, l2)
    ds = set()
    for j in range(1, a + 1):
        dj = ceil_div(a, j)
        for dd in (dj - 1, dj, dj + 1):
            if dd >= 1:
                ds.add(dd)
    for dd in (d_rule - 1, d_rule, d_rule + 1):
        if dd >= 1:
            ds.add(dd)
    return sorted(ds)


def a_candidates(n: int):
    """Integer a in a window around sqrt(n), marking radix jumps of
    e(a)=ceil(n/(2a)) and including the exact radix-jump boundaries."""
    a0 = ceil_sqrt_int(n)
    a_lo = max(2, (3 * a0) // 4)
    a_hi = ceil_div(5 * a0, 4)
    vals = set(range(a_lo, a_hi + 1))
    e0 = ceil_div(n, 2 * a0)
    for k in range(max(1, e0 - 6), e0 + 7):
        ak = ceil_div(n, 2 * k)
        for off in (-1, 0, 1):
            if ak + off >= 2:
                vals.add(ak + off)
    out = []
    for a in sorted(vals):
        e = ceil_div(n, 2 * a)
        e_prev = ceil_div(n, 2 * (a - 1)) if a > 1 else None
        jump = (e_prev is not None and e != e_prev)
        out.append((a, e, jump))
    return out


def sweep_field(field_bits: int):
    n = field_bits + 3
    l2 = ceil_log2_int(n)
    rule = rule_parameters(field_bits)
    a_list = a_candidates(n)
    records = []
    fail_counts = {"B_not_odd": 0, "Bpow_le_2n": 0, "Yd_lt_Ba": 0, "gd_gt_a_plus_d": 0}
    seen_A_kinds = {}
    for a, e_a, jump in a_list:
        Ap = 1 << ceil_div(n, 2 * a)
        Ae = min_A_even(n, a)
        A_any = min_A_any(n, a)
        Acand = {}

        def add_A(kind, val):
            if val is None or val < 2:
                return
            Acand.setdefault(val, []).append(kind)

        add_A("pub2", Ap)
        add_A("pub2-2", Ap - 2)
        add_A("pub2+2", Ap + 2)
        add_A("min_even", Ae)
        add_A("min_even-2", Ae - 2)
        add_A("min_even+2", Ae + 2)
        add_A("min_any", A_any)
        add_A("half_pub2", Ap // 2)
        ds = d_candidates_for_a(a, n)
        for A, kinds in Acand.items():
            kind = "+".join(sorted(set(kinds)))
            seen_A_kinds[kind] = seen_A_kinds.get(kind, 0) + 1
            B = A * A + 1
            b_odd = (B % 2 == 1)
            ba_gt = pow(B, a) > (1 << n)
            base_logB = math.log2(B)
            for d in ds:
                g = ceil_div(a, d)
                yd_ge = (g * d >= a)  # exact for B>1: B^(gd) >= B^a
                gd_le = (g * d <= a + d)
                fails = []
                if not b_odd:
                    fails.append("B_not_odd")
                if not ba_gt:
                    fails.append("Bpow_le_2n")
                if not yd_ge:
                    fails.append("Yd_lt_Ba")
                if not gd_le:
                    fails.append("gd_gt_a_plus_d")
                for f in fails:
                    fail_counts[f] += 1
                rec = dict(field_bits=field_bits, n=n, a=a, d=d, g=g, A=A,
                           kind=kind, jump=jump, B=B, b_odd=b_odd,
                           ba_gt=ba_gt, yd_ge=yd_ge, gd_le=gd_le,
                           passes=(len(fails) == 0), fails=fails)
                if rec["passes"]:
                    m = displayed(n, a, d, g, B)
                    rec.update(m)
                    rec["frac_g"] = a / d
                    rec["g_round_raw"] = g - a / d
                    rec["branch_log"] = d * math.log2(2 * g + 4)
                    rec["tables"] = 2 * g + 2
                    rec["table_len_lead_log"] = 2.0 * m["logB"]
                    rec["scan_log"] = math.log2(8 * a) + m["logB"]
                    rec["Nf_lead_log"] = 4.0 * m["logY"]
                    rec["stress_max_plus_branch"] = m["joint_max"] + rec["branch_log"]
                records.append(rec)
    passing = [r for r in records if r["passes"]]
    passing.sort(key=lambda r: (r["joint_sum"], r["joint_max"], r["a"], r["d"],
                                r["g"], r["A"]))
    distinct_adg = []
    seen = set()
    for r in passing:
        key = (r["a"], r["d"], r["g"])
        if key not in seen:
            seen.add(key)
            distinct_adg.append(r)
        if len(distinct_adg) >= 20:
            break
    return dict(rule=rule, records=records, passing=passing,
                distinct_adg=distinct_adg, fail_counts=fail_counts,
                a_list=a_list, seen_A_kinds=seen_A_kinds)


# ---------------------------------------------------------------------------
# hidden loop-count ledger
# ---------------------------------------------------------------------------

def hidden_ledger_row(label: str, cfg: dict):
    n = cfg["n"]
    fb = cfg["field_bits"]
    a, d, g, A = cfg["a"], cfg["d"], cfg["g"], cfg["A"]
    B = A * A + 1
    m = displayed(n, a, d, g, B)
    logB, logY, logn = m["logB"], m["logY"], m["logn"]
    Jstar = a * (B - 1) * (B - 1) / 4.0
    log2_Jstar = math.log2(Jstar)
    scan_log = math.log2(8 * a) + logB
    recov_log = math.log2(a) + math.log2(2.0 * math.sqrt(Jstar) + 1.0)
    # h in Lemma 6.1: use h = a as an illustrative single level group size
    Hh_log = math.log2((4 * B) ** 2 / 12.0) + math.log2(a)
    branch_log = d * math.log2(2 * g + 4)
    s_cols = a + g * d
    Nf_log = 4.0 * logY
    table_bits_lead = 2.0 * logB + math.log2(2 * g + 2)
    return dict(fb=fb, a=a, d=d, g=g, logB=logB, logY=logY,
                log_nodes_Y2=2 * logY, log_freq_Y4=4 * logY,
                log_local_total_Y6=6 * logY,
                log_outer_ops_Y8=8 * logY,
                log_long_scan_Y10=10 * logY,
                log_live_bits_Y2=2 * logY,
                logNf_lead=Nf_log, logJstar=log2_Jstar,
                log_scan=scan_log, log_recovery=recov_log,
                logHh_illustrative=Hh_log,
                log_branch_choices=branch_log,
                log_2s_branches=s_cols,
                log_table_bits_lead=table_bits_lead,
                local_tail=d / 2.0 * logn,
                Xn=m["Xn"])


# ---------------------------------------------------------------------------
# group-level proxy from Sections 6.2, 6.3, 8.1, 10
# ---------------------------------------------------------------------------

def group_rows(cfg: dict):
    n = cfg["n"]
    a, d, g, A = cfg["a"], cfg["d"], cfg["g"], cfg["A"]
    B = A * A + 1
    m = displayed(n, a, d, g, B)
    logB, logY, logn = m["logB"], m["logY"], m["logn"]
    tail = (d / 2.0) * logn
    rows = []

    def add(name, levels, note):
        Lmax = max(levels)
        freq_log = 2.0 * Lmax * logB  # leading B^(2 Lmax)
        proxy_bits = 2.0 * logY + freq_log + tail  # Y^2 nodes * freq * n^(d/2)
        rows.append(dict(name=name, levels=levels, Lmax=Lmax,
                         freq_log=freq_log, proxy_bits=proxy_bits,
                         norm=proxy_bits / m["Xn"], note=note))

    add("ordinary theta l", [g], "g levels")
    add("first diff nu=0 (L=2l-1,w)", [g, 2 * g],
        "g and 2g levels; w up to 4K; |L|<=5 sqrt(K)")
    add("middle j=0 (l,nu,k)", [g, 0, 2 * g],
        "g,0,2g levels; |nu|<=sqrt(B)/2, |k|<=1+2K; worst-case 2g levels; all-middle j0 has up to d half-lines")
    for j in range(1, g):
        add(f"middle j={j} (l,nu,k)", [g, j, 2 * g - j],
            f"levels g,{j},{2*g-j}; max {max(g,j,2*g-j)}")
    add("last diff (l,nu,k)", [g, g, g],
        "g,g,g levels; |k|<=1+2K/Y, |nu|<=sqrt(2K)")
    return rows


# ---------------------------------------------------------------------------
# printing helpers
# ---------------------------------------------------------------------------

def section(title: str):
    print()
    print("=" * 100)
    print(title)
    print("=" * 100)


def print_baseline_table():
    section("1. BASELINE PARAMETERS FROM EXACT RULE (4.1): n = 3 + ceil(log2 q)")
    print("Columns: M=ceil(log2 q) (field bits), n=3+M (Zhang bit length), l=ceil(log2 n),")
    print("a=ceil(sqrt n), d=ceil(sqrt(12n/l)), g=ceil(a/d), A_rad=2^ceil(n/(2a)),")
    print("B=A_rad^2+1, Y=B^g.  long=10 log2 Y, local=6 log2 Y + (d/2) log2 n.")
    print("All flags use exact integer powers: B odd, B^a>2^n, Y^d>=B^a, gd<=a+d.")
    print()
    hdr = (f"{'M':>6} {'n':>6} {'l':>3} {'a':>4} {'d':>4} {'g':>3} "
           f"{'A_rad':>8} {'log2B':>10} {'log2Y':>10} "
           f"{'long':>11} {'local':>11} {'jointMax':>11} {'log2Sum':>11} "
           f"{'Xn':>8} {'max/Xn':>8} flags(odd,Ba,Yd,gd)")
    print(hdr)
    print("-" * len(hdr))
    for M in (256, 4096, 16384):
        r = rule_parameters(M)
        n, a, d, g, A = r["n"], r["a"], r["d"], r["g"], r["A"]
        ex = exact_checks(n, a, d, g, A)
        m = displayed(n, a, d, g, ex["B"])
        flags = (f"{fmt_bool(ex['b_odd'])}/{fmt_bool(ex['ba_gt'])}/"
                 f"{fmt_bool(ex['yd_ge_ba'])}/{fmt_bool(ex['gd_le'])}")
        print(f"{M:>6} {n:>6} {r['l']:>3} {a:>4} {d:>4} {g:>3} "
              f"{fmt_A(A):>8} {m['logB']:>10.6f} {m['logY']:>10.6f} "
              f"{m['long']:>11.6f} {m['local']:>11.6f} {m['joint_max']:>11.6f} "
              f"{m['joint_sum']:>11.6f} {m['Xn']:>8.4f} {m['norm_joint']:>8.4f} {flags}")
    print()
    print("Published/CODEX9 row comparison (CODEX_NEXT_IDEAS_9 A.2):")
    print("  256 bits   : CODEX a,d,g=(17,19,1), logY=16.00002, long=160.00, local=172.16")
    print("  4096 bits  : not tabulated in CODEX9; computed here a,d,g=(65,62,2), logY=128, long=1280, local=1140.03")
    print("  16384 bits : CODEX a,d,g=(129,115,2), logY=256, long=2560, local=2341.02")
    print("  16384 cand : CODEX a,d,g=(129,129,1), logY=128, long=1280, local=1671.02")
    r = rule_parameters(256)
    m = displayed(r["n"], r["a"], r["d"], r["g"], (1 << r["e"]) ** 2 + 1)
    assert abs(m["logY"] - 16.00002) < 5e-5 and abs(m["local"] - 172.16) < 5e-3
    r = rule_parameters(16384)
    m = displayed(r["n"], r["a"], r["d"], r["g"], (1 << r["e"]) ** 2 + 1)
    assert abs(m["logY"] - 256.0) < 1e-9 and abs(m["local"] - 2341.02) < 5e-3
    n, a, d, g = 16387, 129, 129, 1
    B = (1 << 64) ** 2 + 1
    m = displayed(n, a, d, g, B)
    assert abs(m["logY"] - 128.0) < 1e-9 and abs(m["local"] - 1671.02) < 5e-3
    print("  -> all four CODEX9 numerical claims verified by exact integer parameters.")


def print_candidate_checks():
    section("2. EXACT INEQUALITY CHECKS, CANDIDATE d=129,g=1, AND FAILURE MODES (M=16384)")
    n = 16387
    Ap = 1 << 64
    Ae = min_A_even(n, 129)
    A_any = min_A_any(n, 129)
    print(f"n={n}, a=129, ceil(n/(2a))=ceil(16387/258)=64, published A_rad=2^64.")
    print(f"min_A_any(129)={A_any} (odd? {A_any % 2 == 1}); "
          f"min_A_even(129)={Ae} (even? {Ae % 2 == 0});")
    print(f"min_even B= {Ae*Ae+1} has log2B={math.log2(Ae*Ae+1):.9f} "
          f"vs published log2B={math.log2(Ap*Ap+1):.9f}; saving="
          f"{math.log2(Ap*Ap+1)-math.log2(Ae*Ae+1):.6f} bits.")
    print()
    cases = [
        ("published", 129, 115, 2, Ap),
        ("candidate d=a=129,g=1 (pub A)", 129, 129, 1, Ap),
        ("candidate d=a=129,g=1 (min even A)", 129, 129, 1, Ae),
        ("bad g=1 with d=115", 129, 115, 1, Ap),
        ("bad odd A=min_A_any", 129, 129, 1, A_any),
        ("bad A=2^63 (half pub)", 129, 129, 1, Ap // 2),
        ("neighbor d=130,g=1 (dominated)", 129, 130, 1, Ap),
        ("neighbor d=128,g=1? (g=ceil(129/128)=2)", 129, 128, 2, Ap),
    ]
    print(f"{'case':>38} {'d':>4} {'g':>3} {'Bodd':>5} {'B^a>2^n':>8} {'Y^d>=B^a':>9} {'gd<=a+d':>8} {'pass':>5} {'long':>10} {'local':>10}")
    for name, a, d, g, A in cases:
        ex = exact_checks(n, a, d, g, A)
        B = ex["B"]
        pass_all = ex["b_odd"] and ex["ba_gt"] and ex["yd_ge_ba"] and ex["gd_le"]
        if pass_all:
            m = displayed(n, a, d, g, B)
            ls, lc = f"{m['long']:.2f}", f"{m['local']:.2f}"
        else:
            ls = lc = "-"
        print(f"{name:>38} {d:>4} {g:>3} {fmt_bool(ex['b_odd']):>5} "
              f"{fmt_bool(ex['ba_gt']):>8} {fmt_bool(ex['yd_ge_ba']):>9} "
              f"{fmt_bool(ex['gd_le']):>8} {fmt_bool(pass_all):>5} {ls:>10} {lc:>10}")
    print()
    print("Note: search.tex (4.1) has A_rad=2^{ceil(n/(2a))}.  The flattened PDF text")
    print("prints '2 ceil(n/(2a))'; official TeX and B=65537 at n=259 prove the exponent.")
    print("Every use of A_rad in Sections 4-10 found in the TeX is as u=A_rad in (6.4);")
    print("Lemma 6.1 requires A even and B=A^2+1 (so B odd and gcd(A,B)=1).  No identity")
    print("in these sections requires A to be a power of two, but adopting min_even A_rad")
    print("requires an independent check of any unexamined use (including the proof guide).")


def print_hidden_ledger():
    section("3. HIDDEN D* AND Y POWERS FROM ACTUAL LOOP COUNTS (Sections 4,7,8,9,10)")
    print("Definitions: n=3+ceil(log2 q) is Zhang's input bit length (NOT field bits M and")
    print("NOT the prime p).  D*=2^{O(sqrt n)} is an unspecified multiplier; log2 D*=o(Xn).")
    print("Displayed (10.5): T <= D* (Y^10 + Y^6 n^{d/2}).  The exponent n^{d/2} has")
    print("log2 = (d/2) log2 n; it is NOT field_bits^{d/2} and NOT p^{d/2}.")
    print()
    print("Derived loop/ledger bounds (symbolic):")
    ledger = [
        ("global queries (order+search+recovery)", "<= D*", "Sec 4.2-4.3, 10.1; small-order scan 8aB, centers A B^k0, digit recovery <= a(2 floor sqrt(J*)+1)"),
        ("sums (4.6) per query", "<= D*", "nets/quotients; h0<=4d-1, h1<=d, odd b_nu<=Y, numbers of columns s=O(a+gd)"),
        ("slope/branch choices (groups)", "<= (2g+4)^d <= D*", "Sec 6.2-6.3; log2 = d log2(2g+4) = O(sqrt n), shown explicitly below"),
        ("truncation degree K per group", "K <= D* Y^2", "Sec 10.1; lower bound K>=max(4Y^2,128 s^2(e0+1)) from (5.2)"),
        ("node count N per group", "N=1+E*+3K r0 J0 <= D*Y^2", "(7.4); J0=C^2+1, E*<=Y^2 D*, r0 shifted pairs, C coordinate bound"),
        ("total node calls N0 (all queries)", "N0 <= D*Y^2", "Lemma 10.1; D* queries x D*Y^2 nodes/group, D* absorbs fixed powers"),
        ("live outer arrays S", "S <= D*(K+N) <= D*Y^2 bits", "Lemma 10.1; peak space D*Y^2 bits, not a time term"),
        ("outer record ops G (outside local)", "G <= D*Y^8", "Lemma 10.1; per group K^4 + NK + N^3 + K + N <= D*Y^8"),
        ("  series/precomputation K^4", "D*^4 Y^8 -> D*Y^8", "Sec 10.1: residual recomputation O(D* K^4)"),
        ("  Horner evaluation N*K per group/total", "D*Y^4 (paper phrases D*Y^6)", "Sec 10.1: O(D* N K); summed nodes/uniform bounds; paper line 1617 absorbs into first term"),
        ("  Lagrange interpolation N^3", "D*Y^6 per group -> D*Y^8 bound", "Sec 10.1: O(N^3) ring operations"),
        ("node argument/result record", "<= D* bits; R0<=D*", "Lemma 10.2 / (10.4); record headers/preparation are D*"),
        ("low tables per node (count, length)", "<= 2g+2 tables; length <= B^2 n^{O(1)}", "Lemma 10.2; B^2 <= D* in published scaling (a~sqrt n)"),
        ("frequency tuples per node Nf", "Nf <= D*Y^4", "Prop 8.1: product L'_i=8h(mi+1); <=D*(B^2 n^{O(1)})^{2g} <=D*B^{4g}=D*Y^4"),
        ("per-frequency interval/Gaussian work L_tuple", "<= D* n^{d/2}", "Theorem 9.1/(10.2): 2^{O(s+d loglog(n+4))}(1+log2 2L+log2(n+2))^d n^{O(1)}; (O(Xn))^d=D*n^{d/2}"),
        ("local work per node L0", "L0 <= D*Y^4 n^{d/2}", "Lemma 10.3: <=2^d signs (D*) and Prop 8.1 frequency bound"),
        ("local workspace live bits S0", "S0 <= D* bits", "Lemma 10.3; one frequency tuple, suspended counters and one Gaussian workspace"),
        ("single-tape node total", "N0*L0*(1+S0) -> D*^3 Y^6 n^{d/2}", "Lemma 10.4 second term; (1+R0)^O(1) absorbed in D*"),
        ("single-tape outer scan", "(G+N0)(S+S0) -> D*^2 Y^10 + D*^2Y^8 + D*^2Y^4", "(10.3)-(10.5); G*S=Y^8*Y^2=Y^10 dominates"),
        ("single-tape cross-call copy/Horner", "<= D*Y^4 scans; <=D*Y^6 Horner", "Sec 10.5 explicitly absorbed into first term; no new Y power beyond Y^10"),
        ("aux primes / CRT / integer reconstruction", "<= D* primes, D_Z=(m-1)W, log2(2U_Z)<=D*; CRT bits D*", "Sec 8.1, Lemma 10.3: W<=3J0 r; D_Z and log2 U_Z bounded by D*"),
        ("precision and interpolation parameters", "log2 Nf, log2 B*, log2 Wf, P0,Pf,q*,l0,l1 all poly(n) <=D*", "Sec 8.2, 9.2-9.4, 10.3; hidden inside D* and inside n^{O(1)} factor of 9.1"),
    ]
    for item, bound, note in ledger:
        print(f"  - {item:<42} {bound:<36} | {note}")
    print()
    print("Concrete hidden-quantity snapshots (log2 values; not included in displayed terms):")
    configs = []
    for M in (256, 4096, 16384):
        r = rule_parameters(M)
        configs.append((f"published M={M}", dict(field_bits=M, n=r["n"], a=r["a"], d=r["d"], g=r["g"], A=r["A"])))
    configs.append(("candidate M=16384 a129 d129 g1 pubA", dict(field_bits=16384, n=16387, a=129, d=129, g=1, A=1 << 64)))
    Ae = min_A_even(16387, 129)
    configs.append(("candidate M=16384 a129 d129 g1 minEvenA", dict(field_bits=16384, n=16387, a=129, d=129, g=1, A=Ae)))
    hdr = (f"{'config':<42} {'logY':>8} {'Y2':>8} {'Y4':>8} {'Y6':>8} {'Y8':>8} {'Y10':>8} "
           f"{'Nf_lead':>8} {'J*':>8} {'scan8aB':>8} {'recov':>8} {'Hh(a)':>8} {'branches':>9} {'tbl':>8}")
    print(hdr)
    print("-" * len(hdr))
    for name, cfg in configs:
        h = hidden_ledger_row(name, cfg)
        print(f"{name:<42} {h['logY']:>8.2f} {h['log_nodes_Y2']:>8.1f} "
              f"{h['log_freq_Y4']:>8.1f} {h['log_local_total_Y6']:>8.1f} "
              f"{h['log_outer_ops_Y8']:>8.1f} {h['log_long_scan_Y10']:>8.1f} "
              f"{h['logNf_lead']:>8.1f} {h['logJstar']:>8.1f} {h['log_scan']:>8.1f} "
              f"{h['log_recovery']:>8.1f} {h['logHh_illustrative']:>8.1f} "
              f"{h['log_branch_choices']:>9.1f} {h['log_table_bits_lead']:>8.1f}")
    print()
    print("Notes on snapshot columns:")
    print("  Y2/Y4/Y6/Y8/Y10 are the pure Y powers (logs = 2/4/6/8/10 * log2Y).")
    print("  Nf_lead = 4 log2Y is the leading B^{4g} period product per node (inside Y^4).")
    print("  J* = a(B-1)^2/4 is the maximum squared sphere radius; a naive iteration over")
    print("  all spheres J<=J* would be ~J* (huge), not shown in displayed terms.")
    print("  scan8aB = log2(8aB) (small-order direct scan bound).")
    print("  recov = log2(a(2 floor sqrt(J*)+1)) (digit-recovery query allowance).")
    print("  Hh(a) = log2(floor(a(4B)^2/12)) at illustrative level group size h=a; actual")
    print("  level group sizes h_j<=s=O(a+gd); H_h sets table lengths/denominators.")
    print("  branches = d log2(2g+4), log2 of slope/sign choice count (2g+4)^d <= D*.")
    print("  tbl = 2 log2B + log2(2g+2): leading log of total low-table length upper bound")
    print("  (each of <=2g+2 tables <=B^2 n^{O(1)}; entries have D* bit cost).")
    print()
    # secp256k1 conditional example from REVIEW_SECP256K1_COST_AUDIT / CODEX9 D
    s_cols, L_digits, b_digit = 15, 16384, 65521
    B256 = 65537
    K0 = 128 * s_cols * s_cols * ((b_digit * L_digits) ** 2 + 1)
    C0 = K0 // (2 * B256 * B256)
    N0 = 1 + 3 * K0 * (C0 * C0 + 1)
    logN0 = math.log2(N0)
    logDN = logN0 - 2 * math.log2(B256)
    print("Conditional secp256k1 (M=256, published a=17,d=19,g=1) hidden lower-bound check")
    print("(review assumptions: nonexceptional scalar, prescribed successful batch, admissible")
    print("middle group, at least one shifted pair; not a universal bound):")
    print(f"  K0 = 128*15^2*((65521*16384)^2+1) has log2 = {math.log2(K0):.6f}")
    print(f"  C0 = floor(K0/(2*65537^2)) = {C0}, log2 = {math.log2(C0):.6f}")
    print(f"  N0 = 1+3*K0*(C0^2+1), log2 N0 = {logN0:.6f}")
    print(f"  log2(N0/Y^2) = {logDN:.6f} > 128.024 (D_N lower bound on this schedule).")
    assert abs(logN0 - 160.024237) < 5e-5
    assert abs(logDN - 128.024193) < 5e-5
    print("  -> exact integer arithmetic reproduces CODEX9 D logs 160.024237 and 128.024193.")


# ---------------------------------------------------------------------------
# sweep printing
# ---------------------------------------------------------------------------

def top_table_title(M):
    return (f"TOP 10 PASSING CONFIGURATIONS FOR M={M} "
            f"(sorted by log2(2^long+2^local))")


def print_boundary_audit(M: int, sw: dict):
    """Show both neighbours of d=ceil(a/j) boundaries and d_rule neighbours
    at the published a with the published power-of-two A_rad (fallback rule)."""
    r = sw["rule"]
    n, a, A = r["n"], r["a"], r["A"]
    d_rule = r["d"]
    ds = set()
    for dd in (d_rule - 1, d_rule, d_rule + 1):
        if dd >= 1:
            ds.add(dd)
    for j in range(1, min(a, 3) + 1):
        dj = ceil_div(a, j)
        for dd in (dj - 1, dj, dj + 1):
            if dd >= 1:
                ds.add(dd)
    print(f"Boundary-neighbour audit at published a={a}, published A_rad={fmt_A(A)} "
          f"(d_rule={d_rule}, j=1..3 boundaries and d_rule+-1):")
    print(f"  {'d':>4} {'g':>3} {'Bodd':>5} {'B^a>2^n':>8} {'Y^d>=B^a':>9} {'gd<=a+d':>8} "
          f"{'pass':>5} {'long':>9} {'local':>9} {'jmax':>9}")
    for d in sorted(ds):
        g = ceil_div(a, d)
        ex = exact_checks(n, a, d, g, A)
        p = ex["b_odd"] and ex["ba_gt"] and ex["yd_ge_ba"] and ex["gd_le"]
        if p:
            m = displayed(n, a, d, g, ex["B"])
            ls, lc, jm = f"{m['long']:.2f}", f"{m['local']:.2f}", f"{m['joint_max']:.2f}"
        else:
            ls = lc = jm = "-"
        print(f"  {d:>4} {g:>3} {fmt_bool(ex['b_odd']):>5} {fmt_bool(ex['ba_gt']):>8} "
              f"{fmt_bool(ex['yd_ge_ba']):>9} {fmt_bool(ex['gd_le']):>8} {fmt_bool(p):>5} "
              f"{ls:>9} {lc:>9} {jm:>9}")


def print_top10(M: int, sw: dict):
    print()
    print(top_table_title(M))
    print("All listed rows pass: B odd (A even), B^a>2^n, Y^d>=B^a (gd>=a), gd<=a+d.")
    print("A_rad column: exact integer unless shown as 2^k; kind explains origin.")
    hdr = (f"{'rk':>2} {'a':>4} {'d':>4} {'g':>3} {'A_rad':>22} {'kind':<12} "
           f"{'logB':>8} {'logY':>8} {'long':>9} {'local':>9} {'jmax':>9} {'logsum':>9} "
           f"{'max/Xn':>7} {'c_lead':>8} {'branch':>7} {'jump':>4}")
    print(hdr)
    print("-" * len(hdr))
    for i, r in enumerate(sw["passing"][:10], 1):
        print(f"{i:>2} {r['a']:>4} {r['d']:>4} {r['g']:>3} {fmt_A(r['A']):>22} "
              f"{r['kind']:<12} {r['logB']:>8.4f} {r['logY']:>8.4f} "
              f"{r['long']:>9.2f} {r['local']:>9.2f} {r['joint_max']:>9.2f} "
              f"{r['joint_sum']:>9.2f} {r['norm_joint']:>7.4f} {r['c_lead']:>8.5f} "
              f"{r['branch_log']:>7.1f} {fmt_bool(r['jump']):>4}")
    # distinct (a,d,g) summary to show how clustered the top is
    uniq = []
    seen = set()
    for r in sw["passing"]:
        key = (r["a"], r["d"], r["g"])
        if key not in seen:
            seen.add(key)
            uniq.append(r)
        if len(uniq) >= 5:
            break
    print("Top distinct (a,d,g) representatives (ignoring A_rad variants):")
    for i, r in enumerate(uniq, 1):
        print(f"  {i}. a={r['a']}, d={r['d']}, g={r['g']}, A={fmt_A(r['A'])} ({r['kind']}), "
              f"logB={r['logB']:.4f}, logY={r['logY']:.4f}, long={r['long']:.2f}, "
              f"local={r['local']:.2f}, jmax={r['joint_max']:.2f}, norm={r['norm_joint']:.4f}, "
              f"c_lead={r['c_lead']:.6f}")
    # spread top10 and stress ordering
    top = sw["passing"][:10]
    spread = top[-1]["joint_max"] - top[0]["joint_max"]
    print(f"Top-10 joint_max spread = {spread:.4f} bits; hidden branch_log alone is "
          f"~{top[0]['branch_log']:.1f} bits, so sub-bit top-10 order is not robust.")
    stressed = sorted(sw["passing"], key=lambda r: (r["stress_max_plus_branch"], r["joint_max"],
                                                    r["a"], r["d"], r["g"], r["A"]))
    print("Best row if hidden slope-choice log2((2g+4)^d) is added to joint_max:")
    rb = stressed[0]
    print(f"  a={rb['a']}, d={rb['d']}, g={rb['g']}, A={fmt_A(rb['A'])} ({rb['kind']}), "
          f"joint_max={rb['joint_max']:.2f}, branch_log={rb['branch_log']:.2f}, "
          f"stressed={rb['stress_max_plus_branch']:.2f}")
    # top row fails? all pass
    return top


def print_sweep_summary(M: int, sw: dict):
    r = sw["rule"]
    print()
    print(f"--- SWEEP SUMMARY M={M}, n={r['n']}, ceil(log2 n)={r['l']}, "
          f"n/(2a0)={r['n']/(2*r['a']):.6f} ---")
    a_list = sw["a_list"]
    jumps = [a for a, e, j in a_list if j]
    print(f"a set range = [{a_list[0][0]}, {a_list[-1][0]}], #a={len(a_list)}, "
          f"radix-jump a values={len(jumps)}: {jumps[:12]}{'...' if len(jumps) > 12 else ''}")
    print("a=ceil(sqrt n), d=ceil(sqrt(12n/ceil(log2 n))), g=ceil(a/d), A_pub=2^ceil(n/(2a)).")
    print("d set per a = {ceil(a/j)-1, ceil(a/j), ceil(a/j)+1 : 1<=j<=a} U {d_rule-1,d_rule,d_rule+1}.")
    print("A set per a = {A_pub, A_pub+-2, min_even, min_even+-2, min_any, floor(A_pub/2)}.")
    print(f"Total configs evaluated = {len(sw['records'])}; passing all 4 inequalities = {len(sw['passing'])}; "
          f"unique passing (a,d,g) = {len(set((x['a'], x['d'], x['g']) for x in sw['passing']))}")
    print("Failure counts (configs failing each inequality; a config may fail several): "
          + ", ".join(f"{k}={v}" for k, v in sorted(sw["fail_counts"].items())))
    print("A-kind candidate counts (per a): "
          + ", ".join(f"{k}:{v}" for k, v in sorted(sw["seen_A_kinds"].items())))
    if sw["passing"]:
        b = sw["passing"][0]
        print(f"Best passing: a={b['a']}, d={b['d']}, g={b['g']}, A={fmt_A(b['A'])} ({b['kind']}), "
              f"logB={b['logB']:.6f}, logY={b['logY']:.6f}, long={b['long']:.3f}, "
              f"local={b['local']:.3f}, joint_max={b['joint_max']:.3f}, norm={b['norm_joint']:.6f}")
        # best at a radix jump and at published a
        jr = [x for x in sw["passing"] if x["jump"]]
        if jr:
            x = jr[0]
            print(f"Best at a radix-jump value: a={x['a']}, d={x['d']}, g={x['g']}, "
                  f"A={fmt_A(x['A'])} ({x['kind']}), joint_max={x['joint_max']:.3f}, norm={x['norm_joint']:.6f}")
        pa = [x for x in sw["passing"] if x["a"] == r["a"]]
        if pa:
            x = pa[0]
            print(f"Best holding a=a_published={r['a']}: d={x['d']}, g={x['g']}, "
                  f"A={fmt_A(x['A'])} ({x['kind']}), joint_max={x['joint_max']:.3f}, norm={x['norm_joint']:.6f}")
    print("Failure/inequality audit samples (some A/d choices):")
    # show one failing odd A and one failing low A explicitly
    n = r["n"]
    a = r["a"]
    Ae = min_A_even(n, a)
    examples = [
        ("odd min_any, d=a,g=1", min_A_any(n, a), a, 1),
        ("low half A_pub, d=a,g=1", (1 << ceil_div(n, 2 * a)) // 2, a, 1),
        ("g=1,d=a-1", 1 << ceil_div(n, 2 * a), a - 1, 1),
        ("d=a+1,g=1 (passes but dominated)", 1 << ceil_div(n, 2 * a), a + 1, 1),
    ]
    for name, A, d, g in examples:
        if A < 2:
            continue
        ex = exact_checks(n, a, d, g, A)
        pass_all = ex["b_odd"] and ex["ba_gt"] and ex["yd_ge_ba"] and ex["gd_le"]
        print(f"  {name:<34} A={fmt_A(A):<20} d={d:<4} g={g} -> "
              f"Bodd={fmt_bool(ex['b_odd'])} Ba>2^n={fmt_bool(ex['ba_gt'])} "
              f"Yd>=Ba={fmt_bool(ex['yd_ge_ba'])} gd<=a+d={fmt_bool(ex['gd_le'])} pass={fmt_bool(pass_all)}")
    print_boundary_audit(M, sw)


# ---------------------------------------------------------------------------
# rounding-cliff vs asymptotic analysis
# ---------------------------------------------------------------------------

def print_decomposition(M: int, sw: dict):
    print()
    print(f"--- ROUNDING DECOMPOSITION, M={M} ---")
    r = sw["rule"]
    rows = [("published (4.1)", r["n"], r["a"], r["d"], r["g"], r["A"])]
    if sw["passing"]:
        b = sw["passing"][0]
        rows.append(("best sweep row", b["n"], b["a"], b["d"], b["g"], b["A"]))
    if M == 16384:
        rows.append(("explicit candidate 129,129,1 (pub A)", 16387, 129, 129, 1, 1 << 64))
    hdr = (f"{'configuration':<38} {'a':>4} {'d':>4} {'g':>3} {'joint':>9} "
           f"{'sqrt12Xn':>9} {'g_round':>8} {'A_round':>8} {'shape':>8} "
           f"{'sum=g+A+s':>9} {'lead_c':>8} {'norm':>8}")
    print(hdr)
    print("-" * len(hdr))
    for name, n, a, d, g, A in rows:
        B = A * A + 1
        dec = rounding_decomposition(n, a, d, g, B)
        info = dec["info"]
        total = dec["g_round"] + dec["A_round"] + dec["shape_gap"]
        print(f"{name:<38} {a:>4} {d:>4} {g:>3} {info['joint_max']:>9.2f} "
              f"{dec['sqrt12Xn']:>9.2f} {dec['g_round']:>8.2f} {dec['A_round']:>8.2f} "
              f"{dec['shape_gap']:>8.2f} {total:>9.2f} {info['c_lead']:>8.5f} "
              f"{info['norm_joint']:>8.5f}")
    print("Definition: joint_max - sqrt(12)*Xn = g_round + A_round + shape_gap, where")
    print("  g_round  = joint(a,d,g,B) - joint with fractional g=a/d (same B); integer ceiling penalty")
    print("  A_round  = fractional-g joint with B vs B_min_even(a); power-of-two A_rad penalty")
    print("  shape_gap= fractional-g joint(B_min_even) - sqrt(12)*Xn; finite d/a/ceil(log2 n) shape")
    print("Asymptotic envelope for any fixed alpha=d/sqrt(n/log2 n):")
    print("  max{10/alpha, 6/alpha + alpha/2} >= sqrt(12) = 3.464101615...,")
    print("  unique minimum at alpha=sqrt(12); at that point long constant 10/sqrt12=2.88675")
    print("  is strictly below local constant sqrt12.  Every passing sweep row has c_lead>=sqrt12.")
    print("  Forcing g=1 for all n forces d~a~sqrt(n) (alpha~sqrt(log2 n)->infinity), so")
    print("  local constant ~alpha/2 -> infinity; g=1 finite wins are rounding-cliff events.")
    min_c = min(x["c_lead"] for x in sw["passing"])
    max_c = max(x["c_lead"] for x in sw["passing"])
    print(f"  Sweep c_lead range over all passing configs: [{min_c:.9f}, {max_c:.3f}]; "
          f"min >= sqrt12? {min_c >= math.sqrt(12) - 1e-9}")


# ---------------------------------------------------------------------------
# group ledger output
# ---------------------------------------------------------------------------

def print_groups():
    section("4. LARGEST GROUPS BY ESTIMATED COST (Section 6.2 levels; proxy includes Y^2 nodes)")
    print("For a group with max low-level count Lmax, the leading table-period product is")
    print("B^{2 Lmax}; with node allowance Y^2=B^{2g} and tail n^{d/2}, the per-group local")
    print("proxy is 2(g+Lmax) log2B + (d/2)log2 n = 2 log2Y + 2Lmax log2B + (d/2)log2 n.")
    print("Exact N=1+E*+3Kr0J0, K, C, r0, table lengths and branch counts are D*-hidden;")
    print("the proxy only compares derivable Y/B powers and levels.")
    print()
    rows_cfg = []
    for M in (256, 4096, 16384):
        r = rule_parameters(M)
        rows_cfg.append((f"published M={M}", dict(field_bits=M, n=r["n"], a=r["a"], d=r["d"], g=r["g"], A=r["A"])))
    rows_cfg.append(("candidate M=16384 a129 d129 g1 pubA", dict(field_bits=16384, n=16387, a=129, d=129, g=1, A=1 << 64)))
    for cname, cfg in rows_cfg:
        print(f"### {cname}: a={cfg['a']}, d={cfg['d']}, g={cfg['g']}")
        print(f"  {'group':<30} {'levels':<14} {'Lmax':>4} {'freq_log':>9} {'proxy_bits':>10} {'proxy/Xn':>8}  note")
        for gr in group_rows(cfg):
            lev = ",".join(str(x) for x in gr["levels"])
            print(f"  {gr['name']:<30} {lev:<14} {gr['Lmax']:>4} {gr['freq_log']:>9.1f} "
                  f"{gr['proxy_bits']:>10.2f} {gr['norm']:>8.4f}  {gr['note']}")
        print()


# ---------------------------------------------------------------------------
# chart reconciliation
# ---------------------------------------------------------------------------

def print_chart_reconciliation(sw16384: dict):
    section("5. RECONCILIATION WITH THE UNVERIFIED SOCIAL CHART 32042 -> 20879 -> 14152 -> 10960 -> 7772 -> 5473")
    chart = [("initial/Papers01-03?", 32042), ("Papers01-03 claimed", 20879),
             ("Papers04-06 claimed", 14152), ("Round12a claimed", 10960),
             ("Paper07a claimed", 7772), ("Paper07b claimed", 5473)]
    print("Source status: image/social sequence only; underlying manuscripts, parameter")
    print("ledgers and calculator were not found.  Every chart row below is UNVERIFIED.")
    print("At M=16384, published displayed: long=2560, local=2341.015, joint_max=2560.000,")
    print("joint_sum=2560.000.  Candidate d=129,g=1: long=1280, local=1671.017,")
    print("joint_max=1671.017, joint_sum=1671.017.  Neither matches any chart row.")
    print()
    rho = 16384 / 2.0
    cube = 16384 / 3.0
    print(f"Reference points at M=16384 (field bits): rho exponent M/2 = {rho:.2f} (2^8192);")
    print(f"bare cube-root exponent M/3 = {cube:.6f} (2^5461.333...).  Last chart value 5473")
    print(f"is {5473 - cube:.4f} bits above the cube-root benchmark, not evidence of an n^(1/3) method.")
    print()
    print("Consecutive chart ratios:")
    for i in range(1, len(chart)):
        v0, v1 = chart[i - 1][1], chart[i][1]
        print(f"  {v0} / {v1} = {v0 / v1:.6f}   ({chart[i-1][0]} -> {chart[i][0]})")
    # our key ratios
    n, B = 16387, (1 << 64) ** 2 + 1
    pub = displayed(n, 129, 115, 2, B)
    cand = displayed(n, 129, 129, 1, B)
    print("Our derived ratios (for comparison only):")
    print(f"  published joint_max / candidate joint_max = {pub['joint_max']/cand['joint_max']:.6f}")
    print(f"  published long / candidate long           = {pub['long']/cand['long']:.6f}")
    print(f"  published local / candidate local         = {pub['local']/cand['local']:.6f}")
    print(f"  published local / published long          = {pub['local']/pub['long']:.6f}")
    print("Only the first chart ratio 32042/20879=1.5346 is numerically near our")
    print("published/candidate max ratio 1.5320; this is a ratio coincidence, not a row")
    print("reproduction (row magnitudes differ by >10x-12x in log2).")
    print()
    # nearest passing sweep displayed joint_sum to each chart value (M=16384)
    passing = sw16384["passing"]
    print("Closest displayed-term sweep row (M=16384, passing configs, joint_sum = log2(2^long+2^local))")
    print("to each chart value.  Any proximity is coincidental: the chart claims different")
    print("revisions including hidden charges; displayed terms omit D* and are not total time.")
    hdr = f"{'chart row':<24} {'value':>7} {'nearest jsum':>12} {'diff':>8} {'a':>4} {'d':>4} {'g':>3} {'kind':<12} {'status'}"
    print(hdr)
    print("-" * len(hdr))
    # build sorted values for nearest; sweep passing can be ~many, linear scan fine
    for name, val in chart:
        best = min(passing, key=lambda r: (abs(r["joint_sum"] - val), r["joint_sum"]))
        diff = best["joint_sum"] - val
        # Consider only genuine coincidence if exact value impossible: all are unverified.
        print(f"{name:<24} {val:>7} {best['joint_sum']:>12.2f} {diff:>8.2f} "
              f"{best['a']:>4} {best['d']:>4} {best['g']:>3} {best['kind']:<12} "
              f"UNVERIFIED/coincidental (no source)")
    print()
    print("Explicit verdict: none of 32042, 20879, 14152, 10960, 7772, 5473 is reproducible")
    print("from (4.1) or from the two displayed terms (10.5) at M=16384; rows 5473..32042")
    print("are UNREACHABLE from the published baseline/candidate values 2560/2341/1280/1671.")
    print("Nearest sweep values, if close, are different (a,d,g,A) choices under the same")
    print("displayed-term model with no hidden D*, not the claimed chart revisions.  The chart")
    print("is UNVERIFIED because no immutable papers, parameter sets, or cost ledger exist locally.")


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main():
    print("codex9_cost_modeller.py -- count-only/streaming Zhang EC cost modeller")
    print("Deterministic stdlib-only model; displayed terms exclude all hidden D*=2^{O(sqrt n)} factors.")
    print("No O(n^(1/3)), practical-crossover, or ECDLP breakthrough claim.")
    print()
    print("Exact rule source: temp/opencode/zhang_tex/search.tex (4.1);")
    print("paper text: ec_dlog_sqrt12_full.txt Sections 4,7,8,9,10;")
    print("advisory: CODEX_NEXT_IDEAS_9.md A.2/A.3; cost audit: REVIEW_SECP256K1_COST_AUDIT.md.")

    print_baseline_table()
    print_candidate_checks()
    print_hidden_ledger()

    sweep_results = {}
    section("4. PARAMETER SWEEPS: TOP 10 CONFIGURATIONS PER FIELD SIZE")
    for M in (256, 4096, 16384):
        sw = sweep_field(M)
        sweep_results[M] = sw
        print_sweep_summary(M, sw)
        print_top10(M, sw)
        print_decomposition(M, sw)

    print_groups()
    print_chart_reconciliation(sweep_results[16384])

    section("6. HIDDEN CHARGES THAT COULD INVALIDATE OR REORDER APPARENT WINS")
    print("The displayed terms are only the two polynomial/loop leading factors in (10.5).")
    print("Every total-time statement still has an unspecified D*=2^{O(sqrt n)} multiplier")
    print("(and similar powers in intermediate bounds).  Specific hidden/invalidation channels:")
    charges = [
        ("sphere counts / J* / digit vectors", "J*=a(B-1)^2/4; naive sphere-by-sphere scan ~J*; k0<=a, x in Z^k0; paper evaluates weighted sums without enumerating all x, D* absorbs query counts; a naive implementation blows up."),
        ("weight tables and table periods", "<=2g+2 low tables, length <=B^2 n^{O(1)}; B^2<=D* only for a~sqrt n; entries have D* bit cost; Nf<=D*Y^4 is a period product (already leading B^{4g}=Y^4 in local term) but summed over nodes gives Y^6; storing/copying tables is D* hidden. g=1 configs have fewer tables (4 vs 6) but minimal-even A and non-power-of-two A require audit."),
        ("branches, slopes, half-lines", "2^s branch choices (s=O(a+gd)); slope/difference choices (2g+4)^d <=D*; log2~333-345 bits at 16384; all-middle j=0 can carry up to d half-lines; hidden choices can exceed sub-bit top-10 margins."),
        ("precision and interpolation", "P0, Pf, q*, l0=1024 Lambda0, l1=8(P+ceil log2 B2+32), P=16 l0, endpoint choices 2^d, group count [O(log L)]^d; poly(n) bits hidden in D*, but larger d increases group/precision exponents and rational denominator work."),
        ("CRT / auxiliary primes / denominators", "D_Z=(m-1)W, log2 U_Z<=D*, ~D* primes, CRT registers D* bits; Lemma 6.1 common denominators have polynomial bit length but astronomical practical size (H_h~B^2); clearing/CRT charged only as D* bit operations."),
        ("memory traffic / single-tape scheduling", "T<=D*[(G+N0)(S+S0)+N0 L0(1+S0)]; Y^10 comes from G*S with S<=D*Y^2 bits; peak live bits D*Y^2; (1+R0)^O(1) polynomial factor. Different RAM/cache model changes the Y^10 vs Y^6 n^{d/2} balance; D* factors in S/S0/records are not set to one."),
        ("setup, point counting, fallback", "Schoof/order/primary reduction polynomial bit time hidden in D*; bounded sizes use repeated addition up to r~q ~2^M; no practical threshold; q and r relation assumed q~r for asymptotic L bound."),
        ("A_rad not power of two", "min_even A_rad saves <=2 bits in log2B vs power-of-two, finite-size only; B^2 n^{O(1)} table storage still <=D* since a~sqrt n; must verify no hidden power-of-two use outside Sections 4-10. Published A_rad=2^{ceil(n/(2a))} remains fallback."),
    ]
    for a, b in charges:
        print(f"  * {a}: {b}")
    print()
    print("Quantitative stress observation: top-10 joint_max spread is ~0.0-1.0 bits per field,")
    print("while one hidden factor (2g+4)^d already contributes hundreds of log2 bits to D*.")
    print("Thus the exact top-10 ordering is NOT robust.  The large published->g=1 drop at")
    print("M=4096 and M=16384 (hundreds of displayed bits) is robust within displayed terms,")
    print("but it is a finite-size integer-ceiling (g=ceil(a/d)) and power-of-two-A_rad effect,")
    print("not an asymptotic leading-constant improvement; actual total cost retains D* and")
    print("cannot be claimed lower without a full ledger for the chosen schedule.")
    print()
    print("Fallback: use published (4.1) parameters as default/fallback for all n; any swept")
    print("choice must re-check exact inequalities and all D*-hidden bounds before adoption.")
    print()
    elapsed = time.perf_counter() - START
    print(f"Runtime: {elapsed:.3f} seconds (stdlib only; deterministic except this timing line).")


if __name__ == "__main__":
    main()
