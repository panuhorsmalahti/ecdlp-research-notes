#!/usr/bin/env python3
"""
extfield_crossover_estimate.py

Heuristic cryptographic-scale crossover/resource estimates for the
Gaudry-Diem / Joux-Vitse extension-field index-calculus family E(F_{q^d}),
d = 2..6, plain and double-large-prime (LP), balanced arity m=d and reduced
m=d-1.  Uses measured q=3,5 toy constants from:
  EXT6_INDEX_CALCULUS_TOY.md, EXT345_REDUCED_ARITY_OPTION.md,
  M5_SYMMETRIZED_OPTION.md, EXT6_HYBRID_DESCENT_OPTION.md,
  ext345_reduced_arity_output.txt, ext6_index_calculus_output.txt,
  m5_symmetrized_output.txt.

Runtime < 1 s, stdlib only.  FAMILY-SPECIFIC extension-field track:
requires F_q subset F_{q^d} and factor base x(P) in F_q.  NO prime-field
consequence and NO practical attack claim on standard prime-field curves.

Explicit model (all exponent statements are conditional/heuristic):
  n = q^d, factor base x in F_q, B_x ~ q/2 x-orbits (|F| ~ q).
  Plain yield p_m ~ q^m / (m! n).
    balanced m=d:    p ~ 1/d!,       attempts A ~ (d!/2) q.
    reduced  m=d-1:  p ~ 1/((d-1)! q), attempts A ~ ((d-1)!/2) q^2.
    m=2:             p ~ 1/(2 q^{d-2}), attempts A ~ q^{d-1}.
  Balanced plain subset-opt: choose B_x=b<=q/2; A=d! n/(2^d b^{d-1});
    LA ~ C_LA b^2.  Minimize S*A + C_LA*b^2.
  Double-LP balanced (standard heuristic balance a=(d-1)/d):
    B_x=b=0.5 q^a (a=(d-1)/d); attempts A = kappa q^{2-2/d};
    LA ~ C_LA b^2.  kappa is an unknown O(1) constant (not measured).
  Reduced m=d-1 LP: balance saturates at a=1; same q^2 as plain (no gain).
  LA (sparse Wiedemann): C_LA=2d field ops per column^2, O(d B_x) memory.
  Pollard rho: sqrt(pi n/2) group ops; group add ~ 12 d^2 F_q ops
  (schoolbook extension-field arithmetic proxy, C_ADD=12 d^2).
  Generic solver proxy: Froberg max-columns C_dense cubed dense F_q ops per
  attempt, C_dense^2 field elements memory (worst-case generic estimate,
  NOT a measured or claimed practical solver).
"""

import math

LN2 = math.log(2.0)
POLLARD = math.sqrt(math.pi / 2.0)


def lg(x):
    return math.log(x, 2.0)


def fact(n):
    return math.factorial(n)


def c_add(d):
    return 12.0 * d * d


def c_la(d):
    return 2.0 * d


# Symmetrized Froberg generic max-columns estimates (EXT345 / M5 tables).
FROBERG = {
    (2, 2): 4, (3, 2): 3, (3, 3): 66, (4, 3): 36, (4, 4): 4960,
    (5, 4): 1330, (5, 5): 1581580, (6, 5): 230300, (6, 6): 2063130048,
}
SYM_SUPPORT = {
    (2, 2): 6, (3, 2): 6, (3, 3): 35, (4, 3): 35, (4, 4): 495,
    (5, 4): 495, (5, 5): 20349, (6, 5): 20349, (6, 6): 2760681,
}

# Measured q=3,5 toy rows from ext345_reduced_arity_output.txt / ext345 note.
# key (q,d,m): solver_ms_per_attempt, attempts, bsgs_adds, bsgs_ms
TOY = {
    (3, 3, 2): (0.016, 10, 10, 0.05), (3, 3, 3): (0.085, 3, 10, 0.05),
    (3, 4, 3): (0.045, 11, 9, 0.04), (3, 4, 4): (0.530, 4, 9, 0.04),
    (3, 5, 4): (0.440, 28, 20, 0.11), (3, 5, 5): (1.577, 10, 20, 0.11),
    (3, 6, 5): (1.683, 11, 54, 0.28),
    (5, 3, 2): (0.029, 16, 18, 0.07), (5, 3, 3): (0.117, 8, 18, 0.07),
    (5, 4, 3): (0.110, 63, 49, 0.20), (5, 4, 4): (2.075, 21, 49, 0.20),
    (5, 5, 4): (2.212, 50, 110, 0.60), (5, 5, 5): (9.823, 21, 110, 0.60),
    (5, 6, 5): (12.638, 75, 125, 1.00),
}


def log_cost_terms(d, m, mode, lq, S, kappa=1.0, cla=None):
    """All costs as log2; lq=log2(q), S=per-attempt cost (F_q ops)."""
    if cla is None:
        cla = c_la(d)
    lS = -1e9 if S <= 0 else lg(S)
    if mode == "plain_whole":
        lbx = lq - 1.0
        if m == d:
            lA = lg(fact(d) / 2.0) + lq
        elif m == d - 1:
            lA = lg(fact(d - 1) / 2.0) + 2.0 * lq
        elif m == 2:
            lA = (d - 1.0) * lq
        else:
            raise ValueError((d, m, mode))
    elif mode == "plain_subset":
        assert m == d
        # b_opt = [(d-1) S d! q^d / (2^(d+1) C_LA)]^(1/(d+1)), capped at q/2
        lbopt = (lg(d - 1.0) + lS + lg(fact(d)) + d * lq
                 - (d + 1.0) - lg(cla)) / (d + 1.0)
        lbx = min(lbopt, lq - 1.0)
        lA = lg(fact(d)) + d * lq - d - (d - 1.0) * lbx
    elif mode == "LP_balanced":
        assert m == d
        lbx = lg(0.5) + ((d - 1.0) / d) * lq
        lA = lg(kappa) + (2.0 - 2.0 / d) * lq
    else:
        raise ValueError(mode)
    lrel = lS + lA
    lLA = lg(cla) + 2.0 * lbx
    ltot = max(lrel, lLA) + lg(1.0 + 2.0 ** (-abs(lrel - lLA)))
    lrho = lg(POLLARD * c_add(d)) + 0.5 * d * lq
    return dict(lq=lq, lbx=lbx, lA=lA, lrel=lrel, lLA=lLA,
                ltot=ltot, lrho=lrho)


def mode_exp(d, m, mode):
    if mode == "plain_whole":
        return 2.0 / d
    if mode == "plain_subset":
        return 2.0 / (d + 1.0)
    if mode == "LP_balanced":
        return (2.0 - 2.0 / d) / d
    if mode == "m2":
        return (d - 1.0) / d
    raise ValueError(mode)


def crossover_bits(d, m, mode, S, kappa=1.0, cla=None):
    """Return (bits or None, e_n).  Root-finds the first n (bits) beyond which
    IC total cost stays <= rho in the log-domain model.  For e_n > 1/2 there
    is no crossing (returns None).  For e_n = 1/2 the ratio tends to a
    constant; returns a finite constant-factor crossover if IC wins
    asymptotically, else None."""
    e = mode_exp(d, m, mode)
    if e > 0.5 + 1e-12:
        return None, e  # worse asymptotic exponent: wins at most on tiny-n artifacts

    def f(b):
        c = log_cost_terms(d, m, mode, b / d, S, kappa, cla)
        return c["ltot"] - c["lrho"]

    lo, hi = 1e-3, 20000.0
    if f(lo) <= 0:
        return 0.0, e  # IC already cheaper even at tiny n
    if f(hi) >= 0:
        return None, e  # loses or only ties unfavourably at large n
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:  # IC still more expensive: crossing is to the right
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi), e


def s_threshold(d, m, mode, n_bits, kappa=1.0, cla=None):
    """Max per-attempt solver cost S (F_q ops) to tie rho at n=2^n_bits.
    Returns (log2 S_max or None, cost dict at S=1)."""
    lq = n_bits / d
    c = log_cost_terms(d, m, mode, lq, 1.0, kappa, cla)
    lrho, lLA = c["lrho"], c["lLA"]
    if lLA >= lrho:
        return None, c
    if mode == "plain_subset":
        lo, hi = -100.0, 1000.0

        def win(ls):
            cc = log_cost_terms(d, m, mode, lq, 2.0 ** ls, kappa, cla)
            return cc["ltot"] <= cc["lrho"]

        if not win(hi):
            return None, c
        if win(lo):
            return lo, c
        for _ in range(140):
            mid = 0.5 * (lo + hi)
            if win(mid):
                hi = mid
            else:
                lo = mid
        return hi, c
    # rho - LA = 2^lrho * (1 - 2^(lLA-lrho))
    lmargin = lrho + lg(1.0 - 2.0 ** (lLA - lrho))
    return lmargin - c["lA"], c


def main():
    print("Extension-field index-calculus crossover/resources: E(F_{q^d}), d=2..6")
    print("Gaudry-Diem/Joux-Vitse family; FACTOR BASE x in F_q (needs subfield).")
    print("NOT prime-field ECDLP; no practical attack claim. All exponents are")
    print("heuristic/conditional accounting identities, not ECDLP theorems.")
    print("Constants: C_ADD(d)=12 d^2 F_q ops/group add; C_LA(d)=2d; kappa_LP=1;")
    print("rho=sqrt(pi n/2) group adds; dense solver proxy S=Froberg_maxcols^3 F_q ops.")
    print()

    # ---------------- Section 1: exponent model ----------------
    print("== 1. Heuristic exponent model (n = q^d; BSGS/rho exponent 1/2) ==")
    hdr = (f"{'d':>2} {'m':>2} {'option':<24} {'q-exp':>7} {'n-exp':>8} "
           f"{'beats rho?':<16} {'D=2^(m-1)':>9} {'sym_supp':>10} {'Frob_cols':>13}")
    print(hdr)
    print("-" * len(hdr))
    rows = []
    for d in range(2, 7):
        rows.append((d, d, "balanced m=d plain whole", 2.0, 2.0 / d))
        rows.append((d, d, "balanced m=d plain subset", None, 2.0 / (d + 1)))
        rows.append((d, d, "balanced m=d double-LP", 2.0 - 2.0 / d,
                     (2.0 - 2.0 / d) / d))
        if d >= 3:
            rows.append((d, d - 1, "reduced m=d-1 plain", 2.0, 2.0 / d))
            rows.append((d, d - 1, "reduced m=d-1 double-LP", 2.0, 2.0 / d))
        else:
            rows.append((2, 1, "reduced m=1 (degenerate)", None, None))
        if d >= 3:
            rows.append((d, 2, "low arity m=2 plain", float(d - 1),
                         (d - 1.0) / d))
    for (d, m, name, qe, ne) in rows:
        if ne is None:
            print(f"{d:2d} {m:2d} {name:<24} {'--':>7} {'--':>8} "
                  f"{'degenerate':<16} {'':>9} {'':>10} {'':>13}")
            continue
        if abs(ne - 0.5) < 1e-12:
            verdict = "tie (no gain)"
        elif ne < 0.5:
            verdict = "conditional YES"
        else:
            verdict = "NO (worse)"
        qs = "--" if qe is None else f"{qe:.4f}"
        D = 2 ** (m - 1) if m >= 1 else 1
        fp = FROBERG.get((d, m))
        fps = f"{fp:,d}" if fp else "--"
        ss = SYM_SUPPORT.get((d, m))
        sss = f"{ss:,d}" if ss else "--"
        print(f"{d:2d} {m:2d} {name:<24} {qs:>7} {ne:>8.4f} {verdict:<16} "
              f"{D:>9d} {sss:>10} {fps:>13}")
    print()
    print("Notes: balanced plain whole and reduced plain total = max(attempts, LA) = q^2.")
    print("  Double-LP q^{2-2/d} is the standard heuristic balance (Gaudry-Diem /")
    print("  Joux-Vitse), conditional on a q^{o(1)} per-attempt solver. Reduced")
    print("  m=d-1 has a 1/q yield penalty; its LP balance saturates at B~q, so no")
    print("  LP gain over plain q^2 (boundary extrapolation, not an improved attack).")
    print()

    # ---------------- Section 2: measured toy constants ----------------
    print("== 2. Measured toy solver constants (q=3,5; exact orbit/truth solvers) ==")
    hdr = (f"{'q':>2} {'d':>2} {'m':>2} {'role':<8} {'n':>7} {'Bx':>3} "
           f"{'orbits':>7} {'ms/att':>8} {'att':>3} {'atts*ms':>8} "
           f"{'BSGSms':>7} {'ratio':>8} {'gadd/orbit':>10}")
    print(hdr)
    print("-" * len(hdr))
    for (q, d, m), (msatt, att, badds, bms) in sorted(TOY.items()):
        role = "reduced" if m == d - 1 else ("balanced" if m == d else "low")
        n = q ** d
        bx = {3: 3, 5: 5}[q]
        orbits = math.comb(q + m - 1, m)
        ratio = (att * msatt) / bms
        gadd_ms = bms / badds
        gadd_per_orbit = (msatt / orbits) / gadd_ms
        print(f"{q:2d} {d:2d} {m:2d} {role:<8} {n:>7d} {bx:>3d} {orbits:>7d} "
              f"{msatt:>8.3f} {att:>3d} {att*msatt:>8.2f} {bms:>7.2f} "
              f"{ratio:>8.1f} {gadd_per_orbit:>10.2f}")
    print("  ratio = (attempts * solver ms/attempt)/BSGS ms on same toy instance.")
    print("  gadd/orbit = measured per-orbit solver time / measured BSGS ms per add.")
    print("  All toy runs solved and verified; BSGS beats every toy IC variant.")
    print()

    print("-- m=2 measured solver (EXT6): near-constant ~0.1-0.5 ms/attempt --")
    print("  d=6: q=3 attempts 168 (0.279 ms/att), q=5 7008 (0.212), q=7 31536")
    print("  (0.254); attempts follow q^{d-1}=q^5, not balanced O(q). BSGS at")
    print("  q=7,d=6: 342 adds / 22.95 ms vs total 29.47 s (ratio ~1284).")
    print()

    # ---------------- Section 3: toy enumeration extrapolation ----------------
    print("== 3. Extrapolating measured enumeration/orbit solvers: no crossover ==")
    print("Orbit solvers: S_enum(q) ~ c_orbit*C(q+m-1,m); attempts scale q")
    print("(balanced) or q^2 (reduced), total ~q^{d+1}/m!. m=2 resultant solver")
    print("measured ~constant/attempt and attempts q^{d-1} (total q^{d-1}).")
    print(f"{'d':>2} {'m':>2} {'option':<20} {'total q-exp':>11} {'n-exp':>8} "
          f"{'rho n-exp':>9} {'gap n-exp':>10} {'cross?':>14}")
    print("-" * 80)
    for d in range(3, 7):
        for m, name in ((d, "bal orbit enum"), (d - 1, "red orbit enum")):
            ne = (d + 1.0) / d
            print(f"{d:2d} {m:2d} {name:<20} {float(d+1):>11.1f} {ne:>8.2f} "
                  f"{0.5:>9.2f} {ne-0.5:>10.2f} {'never (worse)':>14}")
    # m=2 resultant solver rows
    for d in (2, 3, 4, 5, 6):
        ne = (d - 1.0) / d
        gap = ne - 0.5
        verdict = "tie (const)" if abs(gap) < 1e-12 else "never (worse)"
        print(f"{d:2d} {2:2d} {'m=2 resultant solver':<20} {float(d-1):>11.1f} "
              f"{ne:>8.2f} {0.5:>9.2f} {gap:>10.2f} {verdict:>14}")
    print("  Also m=5,d=6 MITM 3+2: precompute q^3 time/memory + q^2 scans/attempt")
    print("  x q^2 attempts = q^4 total (n^{2/3}) vs BSGS q^3 (n^{1/2}): never.")
    print("  All enumerated/MITM/resultant escalations are worse than rho at every")
    print("  n (m=2 d=2 ties only in exponent); measured toy ratios (10^2-10^5)")
    print("  only grow. No finite crossover for any measured solver type.")
    print()

    # ---------------- Section 4: crossover bits table ----------------
    print("== 4. Conditional crossover n-bits vs Pollard rho by solver constant S ==")
    print("S = per-attempt elimination cost in F_q ops (constant, q^{o(1)} model).")
    print("LP balanced uses kappa=1. 'never' = exponent >1/2 (loses);")
    print("'tie+c'/'tie-c' = exponent=1/2, ratio stays constant with IC winning/")
    print("losing by c log2 at n=2^256 under the stated S. Froberg = dense C^3.")
    Slabs = ["1", "1e3", "1e6", "1e9", "1e12", "1e15", "1e18"]
    Svals = [1.0, 1e3, 1e6, 1e9, 1e12, 1e15, 1e18]
    shdr = (f"{'d':>2} {'m':>2} {'option':<24} "
            + " ".join(f"{x:>8}" for x in Slabs) + f" {'Froberg':>9} {'e_n':>6}")
    print(shdr)
    print("-" * len(shdr))

    def fmt_x(x, e, S, d, m, mode):
        if x is not None:
            return f"{'<1' if x < 1.0 else format(x, '.1f'):>8}"
        if e > 0.5 + 1e-12:
            return f"{'never':>8}"
        # tie exponent, IC loses constant factor at n=2^256
        c = log_cost_terms(d, m, mode, 256.0 / d, S)
        diff = c["lrho"] - c["ltot"]
        if diff < -0.05:
            return f"{'tie-'+format(-diff,'.1f'):>8}"
        return f"{'tie':>8}"

    options = []
    for d in range(2, 7):
        options.append((d, d, "LP_balanced", "balanced double-LP"))
        if d >= 3:
            options.append((d, d - 1, "plain_whole", "reduced plain/LP boundary"))
        options.append((d, d, "plain_whole", "balanced plain whole"))
        options.append((d, d, "plain_subset", "balanced plain subset-opt"))
    for (d, m, mode, label) in options:
        cells = []
        for s in Svals:
            x, e = crossover_bits(d, m, mode, s)
            cells.append(fmt_x(x, e, s, d, m, mode))
        fp = FROBERG.get((d, m))
        Sf = float(fp) ** 3 if fp else None
        xf, ef = (crossover_bits(d, m, mode, Sf) if Sf else (None, 0.0))
        cf = fmt_x(xf, ef, Sf if Sf else 1.0, d, m, mode)
        e = mode_exp(d, m, mode)
        print(f"{d:2d} {m:2d} {label:<24} " + " ".join(cells)
              + f" {cf:>9} {e:>6.4f}")
    print("  'tie' rows have no asymptotic IC win: outcome is a constant factor")
    print("  that depends entirely on unmeasured S and field/group-add constants.")
    print()

    # ---------------- Section 5: S threshold at crypto sizes ----------------
    print("== 5. Max per-attempt solver cost S* (log2 F_q ops) to tie rho at n=2^b ==")
    print(f"{'d':>2} {'m':>2} {'option':<24} {'b=80':>8} {'b=128':>8} "
          f"{'b=160':>8} {'b=192':>8} {'b=256':>8}")
    print("-" * 80)
    for (d, m, mode, label) in options:
        cells = []
        for b in (80, 128, 160, 192, 256):
            ls, c = s_threshold(d, m, mode, b)
            cells.append(f"{'LA>rho':>8}" if ls is None else f"{ls:8.1f}")
        print(f"{d:2d} {m:2d} {label:<24} " + " ".join(cells))
    print("  Entries are log2(S_max in F_q ops per attempt). If actual per-attempt")
    print("  cost S exceeds S_max, the option loses to rho at that group size.")
    print("  'LA>rho': sparse-Wiedemann LA alone exceeds rho under the constant")
    print("  model (a tie/loss exponent with unfavourable constants).")
    print()

    # ---------------- Section 6: dense Froberg crossover ----------------
    print("== 6. Dense generic Froberg solver proxy: S=C_cols^3, memory C^2 fields ==")
    print(f"{'d':>2} {'m':>2} {'option':<24} {'C_cols':>12} {'log2 S':>7} "
          f"{'cross bits':>10} {'q bits':>7} {'log2 mem@cross MB':>17}")
    print("-" * 90)
    for (d, m, mode, label) in options:
        fp = FROBERG.get((d, m))
        if not fp:
            continue
        Sf = float(fp) ** 3
        xf, e = crossover_bits(d, m, mode, Sf)
        if xf is None:
            xs = f"{'never/tie':>10}"
            qs = "--"
            memstr = "--"
        else:
            xs = f"{'<1' if xf < 1 else format(xf, '.1f'):>10}"
            lq = max(xf, 1e-3) / d
            qs = f"{lq:7.1f}" if xf >= 1 else "--"
            lmem_bytes = 2 * lg(fp) + lg(lq) - 3.0
            memstr = f"{lmem_bytes - 20.0:17.1f}" if xf >= 1 else "--"
        print(f"{d:2d} {m:2d} {label:<24} {fp:>12,d} {lg(Sf):>7.1f} "
              f"{xs} {qs:>7} {memstr:>17}")
    print("  Memory column = log2(dense C^2-field matrix bytes) - 20 at crossover")
    print("  (log2 MB). Generic-form upper estimates, NOT measured solvers.")
    print()

    # ---------------- Section 7: resource accounting at 128/256 bits --------
    print("== 7. Resource accounting at n=2^128 and n=2^256 (log2 units) ==")
    print("Ideal = S=1 F_q op/attempt; Dense = Froberg C^3/attempt. mem=sparse LA")
    print("memory (d+1)*Bx field elements at log2 q bits each, log2 bytes.")
    hdr = (f"{'b':>3} {'d':>2} {'m':>2} {'option':<20} {'lq':>5} {'lBx':>6} "
           f"{'lAtt':>6} {'lLAops':>7} {'lmem':>6} {'lPre':>5} {'lICid':>7} "
           f"{'lICdense':>8} {'lRho':>6} {'id vs rho':>12}")
    print(hdr)
    print("-" * len(hdr))
    for b in (128, 256):
        for (d, m, mode, label) in options:
            if not (label.startswith("balanced double-LP") or
                    label.startswith("reduced plain")):
                continue
            lq = b / d
            c = log_cost_terms(d, m, mode, lq, 1.0)
            fp = FROBERG[(d, m)]
            cc = log_cost_terms(d, m, mode, lq, float(fp) ** 3)
            lmem = lg(d + 1) + c["lbx"] + lg(lq) - 3.0  # bytes
            lpre = lq + lg(lq)  # factor-base enumeration ~ q * log-ish
            diff = c["lrho"] - c["ltot"]
            verdict = f"win +{diff:.1f}" if diff > 0 else f"lose {-diff:.1f}"
            short = ("bal LP" if label.startswith("balanced double")
                     else "red plain")
            print(f"{b:3d} {d:2d} {m:2d} {short:<20} {lq:5.2f} {c['lbx']:6.2f} "
                  f"{c['lA']:6.2f} {c['lLA']:7.2f} {lmem:6.2f} {lpre:5.1f} "
                  f"{c['ltot']:7.2f} {cc['ltot']:8.2f} {c['lrho']:6.2f} {verdict:>12}")
        print()
    print("  lq=log2 q; lBx=log2 x-orbit factor base/relations; lAtt=log2 attempts;")
    print("  lLAops=log2 sparse-Wiedemann F_q ops; lmem=log2 LA memory bytes;")
    print("  lPre~log2 factor-base enumeration ops (q points; curve search/template")
    print("  preprocessing excluded, toy brute-force curve search is non-scalable);")
    print("  lICid/lICdense = log2 total F_q ops with S=1/Froberg C^3; lRho =")
    print("  log2 Pollard-rho F_q ops (C_ADD*sqrt(pi n/2)).")
    print()

    # ---------------- Section 8: uncertainty sensitivity ----------------
    print("== 8. Uncertainty: crossover shift in n-bits per factor in constant ==")
    print("Delta(bits) = log2(factor)/(0.5 - e_n); 10x, 1e3x, 1e6x shifts shown.")
    print(f"{'d':>2} {'m':>2} {'option':<24} {'e_n':>6} {'gap':>6} "
          f"{'10x bits':>9} {'1e3x bits':>10} {'1e6x bits':>10}")
    print("-" * 76)
    for (d, m, mode, label) in options:
        e = mode_exp(d, m, mode)
        gap = 0.5 - e
        if gap <= 1e-12:
            print(f"{d:2d} {m:2d} {label:<24} {e:6.4f} {gap:6.4f} "
                  f"{'tie':>9} {'tie':>10} {'tie':>10}")
        else:
            print(f"{d:2d} {m:2d} {label:<24} {e:6.4f} {gap:6.4f} "
                  f"{1.0/gap:9.1f} {3.0/gap:10.1f} {6.0/gap:10.1f}")
    print("  S, kappa_LP and C_ADD uncertainties all enter as constant factors;")
    print("  e.g. a 10^3 solver-constant error moves d=6 balanced LP by 45 bits")
    print("  and d=5 reduced by 100 bits. Toy constants cannot bound S at all.")
    print()

    # ---------------- Section 9: field-size targets ----------------
    print("== 9. Field-size targets: q-bits = n-bits/d for standard/crossover sizes ==")
    print(f"{'n bits':>7} " + " ".join(f"{'d='+str(d)+' qbits':>11}" for d in range(2, 7)))
    for b in (80, 128, 192, 256):
        print(f"{b:7d} " + " ".join(f"{b/d:11.2f}" for d in range(2, 7)))
    print("  (q may itself be a prime field F_q; group size n=q^d. Standard")
    print("  prime-field curves P-256/secp256k1/Curve25519 are d=1, not this family.)")
    print()

    print("== 10. Bottom line ==")
    print(" * Toy-measured solvers (enumeration/MITM/m=2) NEVER beat BSGS;")
    print("   their total exponents q^{d+1}/m! and q^4 (MITM) are worse than q^{d/2}.")
    print(" * Conditional ideal-solver exponents: balanced double-LP beats rho for")
    print("   d=3..6 (ties d=2); plain balanced/reduced beats rho only for d=5,6")
    print("   (ties d=4; loses d=3); balanced plain subset-opt beats for d>=4.")
    print(" * With dense Froberg C^3 solver constants, conditional crossovers span")
    print("   ~130-377 n-bits: d=4 balanced plain subset ~130 (q~2^32.5);")
    print("   d=5 balanced plain whole ~197 (q~2^39.4); d=3 balanced LP ~199")
    print("   (q~2^66.3); d=4 balanced LP ~231; d=5 reduced plain ~262 (q~2^52.3);")
    print("   d=6 balanced plain whole ~277 (q~2^46.1); d=5 balanced LP ~296;")
    print("   d=6 reduced plain ~302 (q~2^50.3); d=6 balanced LP ~377 (q~2^62.8).")
    print("   A large solver constant penalises LP (more attempts) and balanced")
    print("   m=d is split (m=5 d=6 reduced crosses before m=6 balanced LP).")
    print(" * Every such crossing needs an unbuilt q^{o(1)} solver; toy constants")
    print("   give no upper bound on its constant. No practical attack exists.")
    print(" * Family-specific to E(F_{q^d}) with subfield factor base; NO prime-")
    print("   field ECDLP consequence and no claim on standard prime-field curves.")


if __name__ == "__main__":
    main()
