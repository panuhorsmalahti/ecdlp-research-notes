#!/usr/bin/env python3
"""
c11_component_verify_toy.py

Deterministic, seeded, stdlib-only toy diagnostics for C11-27:
component-aware soundness of randomized batched power-comparison
verification on composite moduli.

Model: cyclic group C_D of order D with residuals
    E_z = V_w^{beta_z} V_z^{-beta_w} = g^{e_z},   e_z mod D,
aggregate check
    prod_z E_z^{r_z} = 1  <=>  sum_z r_z e_z == 0 (mod D).

The script separates:
  (i) theorem-level exact probabilities (1/|H| = product_i 1/h_i),
  (ii) exhaustive tuple counts on small groups,
  (iii) seeded Monte Carlo simulations of batched random trials,
under uniform, truncated, unit-restricted, parity-biased, correlated,
pairwise-correlated and adaptive-adversarial coefficient laws.

Scope/claim discipline: tiny cyclic groups D <= 4050 are diagnostics only.
No cryptographic-scale runtime, no O(n^(1/3)), and no ECDLP claim is made.
All pseudo-randomness is seeded (MASTER_SEED); only the final runtime line
varies between runs.  Entirely ASCII.
"""

import itertools
import math
import random
import time
from collections import Counter
from fractions import Fraction

MASTER_SEED = 20261216
T_START = time.perf_counter()

OUT = []


def emit(s=""):
    print(s)
    OUT.append(s)


def section(title):
    emit("")
    emit("=" * 78)
    emit(title)
    emit("=" * 78)


# ============================================================================
# Number-theoretic helpers and exact probability routines
# ============================================================================

def factor_pp(n):
    """Return list of (prime, exponent, prime_power) for n >= 2."""
    res = []
    x = n
    p = 2
    while p * p <= x:
        if x % p == 0:
            a = 0
            q = 1
            while x % p == 0:
                x //= p
                a += 1
                q *= p
            res.append((p, a, q))
        p = 3 if p == 2 else p + 2
    if x > 1:
        res.append((x, 1, x))
    return res


def reduced_system(exps, D):
    """Reduce sum r_z e_z == 0 mod D to modulus h = |<E_z>| = D/g.

    Returns (h, ep) with gcd(h, ep_1, ..., ep_m) = 1 (unless h = 1).
    """
    g = D
    for e in exps:
        g = math.gcd(g, e % D)
    h = D // g
    if h == 1:
        return 1, [0] * len(exps)
    ep = [((e % D) // g) % h for e in exps]
    return h, ep


def subgroup_order(exps, D):
    g = D
    for e in exps:
        g = math.gcd(g, e % D)
    return D // g


def component_orders(exps, D):
    """Return list of (p, a, q=p^a, h_i) for each prime-power component."""
    out = []
    for (p, a, q) in factor_pp(D):
        g = q
        for e in exps:
            g = math.gcd(g, e % q)
        out.append((p, a, q, q // g))
    return out


def exact_uniform_failure(exps, D):
    h = subgroup_order(exps, D)
    return Fraction(1, h)


def exhaustive_uniform_count(exps, D):
    """Exact count of r in (Z/D)^m with sum r_z e_z == 0 mod D."""
    m = len(exps)
    total = D ** m
    cnt = 0
    for tup in itertools.product(range(D), repeat=m):
        s = 0
        for r, e in zip(tup, exps):
            s += r * e
        if s % D == 0:
            cnt += 1
    return cnt, total


def _step_dp(dist, counts, shift_mult, h):
    new = [0] * h
    for rr, cnt in counts.items():
        shift = (rr * shift_mult) % h
        if shift == 0:
            for s in range(h):
                v = dist[s]
                if v:
                    new[s] += v * cnt
        else:
            for s in range(h):
                v = dist[s]
                if v:
                    new[(s + shift) % h] += v * cnt
    return new


def exact_iid_failure(exps, D, residues):
    """Exact failure probability for iid r_z uniform on residue list."""
    h, ep = reduced_system(exps, D)
    if h == 1:
        return Fraction(1, 1)
    counts = {}
    for r in residues:
        rr = r % h
        counts[rr] = counts.get(rr, 0) + 1
    dist = [0] * h
    dist[0] = 1
    for a in ep:
        dist = _step_dp(dist, counts, a % h, h)
    total = len(residues) ** len(exps)
    return Fraction(dist[0], total)


def exact_groups_failure(exps, D, groups, residues):
    """Exact failure probability when all indices in each group share one
    coefficient r_g drawn uniformly from residues (groups partition indices)."""
    h, ep = reduced_system(exps, D)
    if h == 1:
        return Fraction(1, 1)
    counts = {}
    for r in residues:
        rr = r % h
        counts[rr] = counts.get(rr, 0) + 1
    dist = [0] * h
    dist[0] = 1
    for g in groups:
        gs = sum(ep[i] for i in g) % h
        dist = _step_dp(dist, counts, gs, h)
    total = len(residues) ** len(groups)
    return Fraction(dist[0], total)


def exact_law_failure(exps, D, law):
    kind = law[0]
    h, ep = reduced_system(exps, D)
    if kind == "uniform":
        return Fraction(1, h)
    if kind == "iid":
        return exact_iid_failure(exps, D, law[1])
    if kind == "groups":
        return exact_groups_failure(exps, D, law[1], law[2])
    if kind == "groups_uniform":
        return exact_groups_failure(exps, D, law[1], tuple(range(h)))
    if kind == "parity_bias":
        # Only used for order-2-only vectors: h=2 and all ep odd.
        assert h == 2 and all(a % 2 == 1 for a in ep)
        pi = Fraction(law[1], law[2])
        k = len(ep)
        return (1 + (1 - 2 * pi) ** k) / 2
    raise ValueError("unknown law " + str(kind))


def simulate_uniform_accepts(exps, D, trials, rng):
    """Simulate uniform r_z in Z/D; reduced to modulus h=|H| (h | D)."""
    h, ep = reduced_system(exps, D)
    if h == 1:
        return trials
    m = len(ep)
    acc = 0
    rr = rng.randrange
    for _ in range(trials):
        s = 0
        for a in ep:
            s += rr(h) * a
        if s % h == 0:
            acc += 1
    return acc


def simulate_law_accepts(exps, D, law, trials, rng):
    kind = law[0]
    h, ep = reduced_system(exps, D)
    if h == 1:
        return trials
    if kind == "uniform":
        return simulate_uniform_accepts(exps, D, trials, rng)
    acc = 0
    if kind == "iid":
        residues = law[1]
        choices = [r % h for r in residues]
        for _ in range(trials):
            s = 0
            for a in ep:
                s += rng.choice(choices) * a
            if s % h == 0:
                acc += 1
        return acc
    if kind == "groups" or kind == "groups_uniform":
        groups = law[1]
        if kind == "groups":
            choices = [r % h for r in law[2]]
        else:
            choices = list(range(h))
        gs_list = [sum(ep[i] for i in g) % h for g in groups]
        for _ in range(trials):
            s = 0
            for gs in gs_list:
                s += rng.choice(choices) * gs
            if s % h == 0:
                acc += 1
        return acc
    if kind == "parity_bias":
        assert h == 2 and all(a % 2 == 1 for a in ep)
        prob = law[1] / law[2]
        for _ in range(trials):
            s = 0
            for _a in ep:
                if rng.random() < prob:
                    s += 1
            if s % 2 == 0:
                acc += 1
        return acc
    raise ValueError("unknown law " + str(kind))


def stat_ok(acc, trials, p):
    p = float(p)
    if p == 0.0:
        return acc == 0
    if p == 1.0:
        return acc == trials
    exp = trials * p
    sigma = math.sqrt(max(0.0, trials * p * (1.0 - p)))
    return abs(acc - exp) <= 5.0 * sigma + 5.0


# ============================================================================
# PART 1: uniform coefficients: exact theorem vs exhaustive vs simulation
# ============================================================================

def run_uniform_component_table(rng):
    emit("1. Uniform r_z mod D: component orders, exact 1/|H|, exhaustive counts, simulation")
    emit("   Model: cyclic C_D, E_z=g^{e_z}, H=<E_z>, h=|H|=D/gcd(D,e_z); D=prod q_i,")
    emit("   h_i=|image of H in C_{q_i}|, exact failure Pr[prod E_z^{r_z}=1] = 1/h = prod_i 1/h_i.")
    emit("   'exh' is brute-force count of accepting tuples over all of (Z/D)^m (only D^m<=50000).")
    emit("")
    emit("%-5s %-6s %-30s %-8s %-9s %-11s %-8s %-13s %-7s %-7s %-8s %s" %
         ("D", "h_i", "case", "h", "exact", "1/lmin", "exh", "trials", "acc", "emp", "stat", "note"))
    cases = [
        (6, "order-2 comp only (2 of 3 z)", [3, 0, 3]),
        (6, "order-3 comp only", [2, 4, 0]),
        (12, "order-2 in 4-comp", [6, 0, 6]),
        (12, "order-3 in 3-comp", [4, 4, 0]),
        (18, "shallow order-3 in 9-comp", [6, 0, 6]),
        (18, "order-9 in 9-comp", [2, 2, 0]),
        (36, "order-3 in 9-comp", [12, 12]),
        (36, "order-4 in 4-comp", [9, 9]),
        (45, "order-3 comp (dependent 1,-1)", [15, 30]),
        (45, "order-5 comp", [9, 9]),
        (45, "non-generator order 15 (3^2*5)", [3]),
        (45, "generator order 45", [1]),
        (30, "incompatible comps 2,3,5", [15, 10, 6]),
        (210, "incompatible comps 2,3", [105, 70]),
        (90, "order-2 comp only", [45, 45, 0, 45]),
        (90, "order-3 comp only", [30, 60, 0, 30]),
        (90, "order-5 comp only", [18, 36, 0, 18]),
        (90, "incompatible comps 2,3", [45, 30, 0, 0]),
        (90, "incompatible comps 2,5", [45, 18, 0, 0]),
        (90, "incompatible comps 2,3,5", [45, 30, 18, 0]),
        (4050, "single shallow order-3 in 3^4", [1350]),
        (4050, "shallow order-3 in 3^4", [1350, 1350, 0, 1350]),
        (4050, "order-9 in 3^4", [450, 450, 0, 450]),
        (4050, "order-27 in 3^4", [150, 150, 0, 150]),
        (4050, "order-81 generator in 3^4", [50, 50, 0, 50]),
        (4050, "mixed valuations order-9 in 3^4", [450, 1350, 0, 0]),
        (4050, "order-5 shallow in 5^2", [810, 810, 0, 810]),
        (4050, "order-25 in 5^2", [162, 162, 0, 162]),
        (210, "incompatible comps 3,5", [0, 70, 42, 0]),
        (210, "incompatible comps 2,5,7", [105, 0, 42, 30]),
        (210, "incompatible comps 2,3,5,7", [105, 70, 42, 30]),
        (90, "all-trivial control", [0, 0, 0, 0]),
        (210, "all-trivial control", [0, 0, 0, 0]),
    ]
    total_trials = 0
    total_nontrivial_trials = 0
    total_trivial_trials = 0
    total_accepts_nontrivial = 0
    total_false_rejects_trivial = 0
    exhaustive_cases = 0
    exhaustive_tuples = 0
    all_ok = True
    for ci, (D, desc, exps) in enumerate(cases):
        h = subgroup_order(exps, D)
        comps = component_orders(exps, D)
        hi = [c[3] for c in comps]
        prod_hi = 1
        for v in hi:
            prod_hi *= v
        assert prod_hi == h
        lmin = min(p for (p, a, q) in factor_pp(D))
        exact = Fraction(1, h)
        trivial = (h == 1)
        # exhaustive count when small
        exh_str = "-"
        if D ** len(exps) <= 50000:
            cnt, tot = exhaustive_uniform_count(exps, D)
            if trivial:
                ex_ok = (cnt == tot)
            else:
                ex_ok = (cnt * h == tot) and (cnt == tot // h)
                assert ex_ok
            exhaustive_cases += 1
            exhaustive_tuples += tot
            all_ok = all_ok and ex_ok
            exh_str = "%d/%d" % (cnt, tot)
        trials = 4000 if trivial else 20000
        local_rng = random.Random(MASTER_SEED + 10000 + ci)
        acc = simulate_uniform_accepts(exps, D, trials, local_rng)
        emp = acc / trials
        if trivial:
            ok = (acc == trials)
            note = "control 0 false rejects" if ok else "FAIL"
            total_trivial_trials += trials
            total_false_rejects_trivial += (trials - acc)
        else:
            ok = stat_ok(acc, trials, exact)
            note = "exact<=1/lmin" if exact <= Fraction(1, lmin) else "FAIL"
            ok = ok and (exact <= Fraction(1, lmin) + Fraction(1, 10**18))
            total_nontrivial_trials += trials
            total_accepts_nontrivial += acc
        total_trials += trials
        all_ok = all_ok and ok
        emit("%-5d %-6s %-30s %-8d %-9s %-11s %-8s %-13d %-7d %-8.6f %s %s" %
             (D, ",".join(str(x) for x in hi), desc[:30], h, str(exact),
              ("n/a" if trivial else "1/%d" % lmin), exh_str, trials, acc, emp,
              "PASS" if ok else "FAIL", note))
    emit("")
    emit("   Summary: %d cases (%d nontrivial trials with %d accepts; %d trivial control trials "
         "with %d false rejects)." %
         (len(cases), total_nontrivial_trials, total_accepts_nontrivial,
          total_trivial_trials, total_false_rejects_trivial))
    emit("   Exhaustive counts: %d cases, %d tuples, exact relation count*h=total PASS=%s." %
         (exhaustive_cases, exhaustive_tuples, all_ok))
    return {
        "cases": len(cases),
        "trials": total_trials,
        "nontrivial_trials": total_nontrivial_trials,
        "trivial_trials": total_trivial_trials,
        "nontrivial_accepts": total_accepts_nontrivial,
        "false_rejects": total_false_rejects_trivial,
        "exhaustive_cases": exhaustive_cases,
        "exhaustive_tuples": exhaustive_tuples,
        "all_ok": all_ok,
    }


# ============================================================================
# PART 2: truncated / correlated / nonuniform coefficient stress tests
# ============================================================================

def run_stress_tables(rng):
    emit("")
    emit("2. Coefficient-law stress tests: exact DP/formula vs seeded simulation")
    emit("   Exact = Fraction from DP over h=|H| (iid laws) or closed-form count")
    emit("   (group-correlated / parity-bias laws).  Sim = seeded batched trials.")
    emit("   Truncated law iid U[0,R): r_z independent uniform in {0,...,R-1}.")
    emit("   'all r_z=r' means a single shared r; groups (0,1),(2,3) means r0=r1, r2=r3.")
    odd90 = tuple(range(1, 90, 2))
    odd210 = tuple(range(1, 210, 2))

    families = []

    # Family A: order-2 component only, D = 90 = 2 * 9 * 5
    famA = [
        ("k=3 uniform mod D", 90, [45, 45, 45], ("uniform",)),
        ("k=2 uniform mod D", 90, [45, 45], ("uniform",)),
        ("k=3 iid U[0,2)", 90, [45, 45, 45], ("iid", tuple(range(2)))),
        ("k=3 iid U[0,3)", 90, [45, 45, 45], ("iid", tuple(range(3)))),
        ("k=3 iid U[0,5)", 90, [45, 45, 45], ("iid", tuple(range(5)))),
        ("k=3 iid U[0,9)", 90, [45, 45, 45], ("iid", tuple(range(9)))),
        ("k=2 iid U[0,3)", 90, [45, 45], ("iid", tuple(range(3)))),
        ("k=3 odd units only", 90, [45, 45, 45], ("iid", odd90)),
        ("k=2 odd units only", 90, [45, 45], ("iid", odd90)),
        ("k=3 all r_z=r uniform mod D", 90, [45, 45, 45], ("groups_uniform", ((0, 1, 2),))),
        ("k=2 all r_z=r uniform mod D", 90, [45, 45], ("groups_uniform", ((0, 1),))),
        ("k=3 all r_z=r, r in U[0,3)", 90, [45, 45, 45], ("groups", ((0, 1, 2),), (0, 1, 2))),
        ("k=3 parity bias Pr[odd]=1/4", 90, [45, 45, 45], ("parity_bias", 1, 4)),
        ("k=2 parity bias Pr[odd]=1/4", 90, [45, 45], ("parity_bias", 1, 4)),
    ]
    families.append(("2A. Order-2 component only (D=90=2*9*5, residuals e=45)", famA))

    # Family B: small odd-prime components, D = 90 = 2 * 3^2 * 5
    famB = [
        ("order-3 c=[1,2,1] uniform mod D", 90, [30, 60, 30], ("uniform",)),
        ("order-3 iid U[0,2)", 90, [30, 60, 30], ("iid", tuple(range(2)))),
        ("order-3 iid U[0,3)", 90, [30, 60, 30], ("iid", tuple(range(3)))),
        ("order-3 iid U[0,4)", 90, [30, 60, 30], ("iid", tuple(range(4)))),
        ("order-3 iid U[0,5)", 90, [30, 60, 30], ("iid", tuple(range(5)))),
        ("order-3 odd units only", 90, [30, 60, 30], ("iid", odd90)),
        ("single order-3 uniform mod D", 90, [30], ("uniform",)),
        ("single order-3 iid U[0,2)", 90, [30], ("iid", tuple(range(2)))),
        ("single order-3 iid U[0,4)", 90, [30], ("iid", tuple(range(4)))),
        ("single order-3 iid U[0,5)", 90, [30], ("iid", tuple(range(5)))),
        ("dependent [1,-1] independent uniform", 90, [30, 60], ("uniform",)),
        ("dependent [1,-1] all r_z=r uniform", 90, [30, 60], ("groups_uniform", ((0, 1),))),
        ("dependent [1,-1] all r_z=r, U[0,2)", 90, [30, 60], ("groups", ((0, 1),), (0, 1))),
        ("order-5 c=[1,2,1] uniform mod D", 90, [18, 36, 18], ("uniform",)),
        ("order-5 iid U[0,2)", 90, [18, 36, 18], ("iid", tuple(range(2)))),
        ("order-5 iid U[0,3)", 90, [18, 36, 18], ("iid", tuple(range(3)))),
        ("single order-5 iid U[0,2)", 90, [18], ("iid", tuple(range(2)))),
        ("single order-5 iid U[0,3)", 90, [18], ("iid", tuple(range(3)))),
        ("single order-5 iid U[0,6)", 90, [18], ("iid", tuple(range(6)))),
        ("sum-zero c=[1,2,3,4] independent uniform", 90, [18, 36, 54, 72], ("uniform",)),
        ("sum-zero c=[1,2,3,4] all r_z=r uniform", 90, [18, 36, 54, 72], ("groups_uniform", ((0, 1, 2, 3),))),
        ("sum-zero c=[1,2,3,4] all r_z=r, U[0,3)", 90, [18, 36, 54, 72], ("groups", ((0, 1, 2, 3),), (0, 1, 2))),
    ]
    families.append(("2B. Small odd-prime components (D=90: 3-component e=30*c, 5-component e=18*c)", famB))

    # Family C: high prime-power components, D = 4050 = 2 * 3^4 * 5^2
    famC = [
        ("3^4 order-81 c=[1,1,1] uniform", 4050, [50, 50, 50], ("uniform",)),
        ("3^4 order-81 iid U[0,2)", 4050, [50, 50, 50], ("iid", tuple(range(2)))),
        ("3^4 order-81 iid U[0,3)", 4050, [50, 50, 50], ("iid", tuple(range(3)))),
        ("3^4 order-81 iid U[0,4)", 4050, [50, 50, 50], ("iid", tuple(range(4)))),
        ("3^4 order-81 iid U[0,5)", 4050, [50, 50, 50], ("iid", tuple(range(5)))),
        ("3^4 order-81 all r_z=r uniform", 4050, [50, 50, 50], ("groups_uniform", ((0, 1, 2),))),
        ("3^4 order-81 cancel c=[1,80] independent uniform", 4050, [50, 4000], ("uniform",)),
        ("3^4 order-81 cancel c=[1,80] all r_z=r uniform", 4050, [50, 4000], ("groups_uniform", ((0, 1),))),
        ("3^4 shallow order-3 c=[27,27,27] independent uniform", 4050, [1350, 1350, 1350], ("uniform",)),
        ("3^4 shallow order-3 all r_z=r uniform", 4050, [1350, 1350, 1350], ("groups_uniform", ((0, 1, 2),))),
        ("3^4 shallow order-3 iid U[0,2)", 4050, [1350, 1350, 1350], ("iid", tuple(range(2)))),
        ("3^4 shallow single order-3 iid U[0,2)", 4050, [1350], ("iid", tuple(range(2)))),
        ("3^4 shallow single order-3 iid U[0,5)", 4050, [1350], ("iid", tuple(range(5)))),
        ("3^4 order-27 c=[3,3,3] uniform", 4050, [150, 150, 150], ("uniform",)),
        ("3^4 order-27 all r_z=r uniform", 4050, [150, 150, 150], ("groups_uniform", ((0, 1, 2),))),
        ("3^4 order-27 iid U[0,2)", 4050, [150, 150, 150], ("iid", tuple(range(2)))),
        ("5^2 shallow order-5 sum-zero c=[5,5,5,10] uniform", 4050, [810, 810, 810, 1620], ("uniform",)),
        ("5^2 shallow order-5 sum-zero all r_z=r uniform", 4050, [810, 810, 810, 1620], ("groups_uniform", ((0, 1, 2, 3),))),
        ("5^2 order-25 sum-zero c=[1,4,20] uniform", 4050, [162, 648, 3240], ("uniform",)),
        ("5^2 order-25 sum-zero all r_z=r uniform", 4050, [162, 648, 3240], ("groups_uniform", ((0, 1, 2),))),
    ]
    families.append(("2C. High prime-power components (D=4050=2*3^4*5^2; e=50*c in 3^4, e=162*c in 5^2)", famC))

    # Family D: several incompatible CRT components, D = 210 = 2 * 3 * 5 * 7
    famD = [
        ("2,3,5,7 comps [105,70,42,30] uniform", 210, [105, 70, 42, 30], ("uniform",)),
        ("2,3,5,7 comps iid U[0,2)", 210, [105, 70, 42, 30], ("iid", tuple(range(2)))),
        ("2,3,5,7 comps iid U[0,3)", 210, [105, 70, 42, 30], ("iid", tuple(range(3)))),
        ("2,3,5,7 comps iid U[0,5)", 210, [105, 70, 42, 30], ("iid", tuple(range(5)))),
        ("2,3,5,7 comps iid U[0,7)", 210, [105, 70, 42, 30], ("iid", tuple(range(7)))),
        ("2,3,5,7 comps iid U[0,30)", 210, [105, 70, 42, 30], ("iid", tuple(range(30)))),
        ("2,3,5,7 comps odd units only", 210, [105, 70, 42, 30], ("iid", odd210)),
        ("2,3 comps [105,175] uniform", 210, [105, 175], ("uniform",)),
        ("2,3 comps [105,175] all r_z=r uniform", 210, [105, 175], ("groups_uniform", ((0, 1),))),
        ("2,3 comps [105,105,70,140] uniform", 210, [105, 105, 70, 140], ("uniform",)),
        ("2,3 comps [105,105,70,140] pairwise shared r", 210, [105, 105, 70, 140],
         ("groups_uniform", ((0, 1), (2, 3)))),
        ("2,3,5,7 comps all r_z=r uniform", 210, [105, 70, 42, 30], ("groups_uniform", ((0, 1, 2, 3),))),
        ("2,3,5,7 comps all r_z=r, r in U[0,2)", 210, [105, 70, 42, 30],
         ("groups", ((0, 1, 2, 3),), (0, 1))),
    ]
    families.append(("2D. Incompatible CRT components (D=210=2*3*5*7; component orders 2,3,5,7)", famD))

    total_rows = 0
    total_trials = 0
    all_ok = True
    for fam_title, rows in families:
        emit("")
        emit("   " + fam_title)
        emit("   %-44s %-5s %-14s %-9s %-7s %-7s %-8s %s" %
             ("law / case", "h", "exact", "exact_dec", "trials", "acc", "emp", "stat"))
        for ri, (desc, D, exps, law) in enumerate(rows):
            h = subgroup_order(exps, D)
            exact = exact_law_failure(exps, D, law)
            assert exact.denominator > 0 and 0 <= exact <= 1
            trials = 10000
            local_rng = random.Random(MASTER_SEED + 20000 + 100 * len(families) + ri + 1000 * total_rows)
            acc = simulate_law_accepts(exps, D, law, trials, local_rng)
            emp = acc / trials
            ok = stat_ok(acc, trials, exact)
            all_ok = all_ok and ok
            total_rows += 1
            total_trials += trials
            emit("   %-44s %-5d %-14s %-9.6f %-7d %-7d %-8.6f %s" %
                 (desc[:44], h, str(exact), float(exact), trials, acc, emp,
                  "PASS" if ok else "FAIL"))
    emit("")
    emit("   Summary: %d stress cases, %d simulated trials, all within 5-sigma+5 of exact: %s." %
         (total_rows, total_trials, "PASS" if all_ok else "FAIL"))
    return {"rows": total_rows, "trials": total_trials, "all_ok": all_ok}


# ============================================================================
# PART 3: adaptive resampling / post-selection bias and controls
# ============================================================================

def aggregate_pass(exps, idxs, D, rng):
    s = 0
    for i in idxs:
        r = rng.randrange(D)
        s += r * exps[i]
    return (s % D == 0)


def run_adaptive_bias_tests(rng):
    emit("")
    emit("3. Adaptive resampling, post-selection, adversarial dependence, controls")
    D = 90
    exps = [45, 45, 45]  # order-2 component only, h=2, m=3
    h = subgroup_order(exps, D)
    exact_one = Fraction(1, h)
    trials = 20000
    emit("   Fixed residual exps=[45,45,45] in Z/90 (order-2 component only, h=%d, single-batch exact=1/2)." % h)

    # single batch
    def run_single(rng_local):
        acc = 0
        for _ in range(trials):
            if aggregate_pass(exps, [0, 1, 2], D, rng_local):
                acc += 1
        return acc

    # AND of t independent batches: accept iff all pass
    def run_and(t, rng_local):
        acc = 0
        for _ in range(trials):
            allp = True
            for _k in range(t):
                if not aggregate_pass(exps, [0, 1, 2], D, rng_local):
                    allp = False
                    break
            if allp:
                acc += 1
        return acc

    # OR of T independent batches: accept iff any passes
    def run_or(T, rng_local):
        acc = 0
        for _ in range(trials):
            anyp = False
            for _k in range(T):
                if aggregate_pass(exps, [0, 1, 2], D, rng_local):
                    anyp = True
                    break
            if anyp:
                acc += 1
        return acc

    # resample until pass (capped at 100 draws); expected draws if cap not hit
    def run_until_pass(rng_local):
        acc = 0
        draws_total = 0
        max_draws = 0
        for _ in range(trials):
            draws = 0
            while True:
                draws += 1
                if aggregate_pass(exps, [0, 1, 2], D, rng_local):
                    acc += 1
                    break
                if draws >= 100:
                    break
            draws_total += draws
            if draws > max_draws:
                max_draws = draws
        return acc, draws_total, max_draws

    rows = []
    acc = run_single(random.Random(MASTER_SEED + 30001))
    rows.append(("single batch: accept iff pass", exact_one, acc, trials,
                 "proper; failure 1/h"))
    for t in (2, 3):
        acc = run_and(t, random.Random(MASTER_SEED + 30010 + t))
        p = exact_one ** t
        rows.append(("AND of t=%d fresh batches (all must pass)" % t, p, acc, trials,
                     "proper repetition; failure (1/h)^t"))
    for T in (2, 3):
        acc = run_or(T, random.Random(MASTER_SEED + 30020 + T))
        p = 1 - (1 - exact_one) ** T
        rows.append(("OR of T=%d fresh batches (any pass accepted)" % T, p, acc, trials,
                     "post-selection bias; failure 1-(1-1/h)^T"))
    acc, draws_total, max_draws = run_until_pass(random.Random(MASTER_SEED + 30030))
    rows.append(("resample until a batch passes (cap 100)", Fraction(1, 1), acc, trials,
                 "adaptive stopping; failure -> 1; mean draws %.0f (sim %.4f, max %d)" %
                 (float(1 / exact_one), draws_total / trials, max_draws)))

    emit("   %-50s %-10s %-9s %-7s %-8s %s" %
         ("protocol", "exact", "exact_dec", "trials", "emp", "stat / note"))
    all_ok = True
    for (name, p, acc, tr, note) in rows:
        ok = stat_ok(acc, tr, p)
        if name.startswith("resample"):
            ok = (acc == tr) and ok
        all_ok = all_ok and ok
        emit("   %-50s %-10s %-9.6f %-7d %-8.6f %s | %s" %
             (name[:50], str(p), float(p), tr, acc / tr,
              "PASS" if ok else "FAIL", note))

    # Adaptive adversary: residual chosen after seeing r.
    # D=90, m=2.  If r=(0,0), choose e=(1,0); else e=(r2, -r1).  Then
    # r.e = 0 mod D always and e != 0 always.
    adv_trials = trials
    rng_adv = random.Random(MASTER_SEED + 30040)
    acc_adv = 0
    nonzero_res = 0
    for _ in range(adv_trials):
        r1 = rng_adv.randrange(90)
        r2 = rng_adv.randrange(90)
        if r1 == 0 and r2 == 0:
            e1, e2 = 1, 0
        else:
            e1, e2 = r2 % 90, (-r1) % 90
        if e1 % 90 != 0 or e2 % 90 != 0:
            nonzero_res += 1
        if (r1 * e1 + r2 * e2) % 90 == 0:
            acc_adv += 1
    ok_adv = (acc_adv == adv_trials) and (nonzero_res == adv_trials)
    all_ok = all_ok and ok_adv
    emit("   adaptive adversary (D=90, m=2): r drawn uniform, then e=(r2,-r1) or (1,0) if r=0;")
    emit("     nonzero residuals=%d/%d, false accepts=%d/%d (exact failure=1), %s (violates fixed-residual hypothesis)." %
         (nonzero_res, adv_trials, acc_adv, adv_trials, "MATCHES exact=1" if ok_adv else "FAIL"))

    # False-reject controls: all residuals trivial => every protocol accepts.
    triv = [0, 0, 0]
    ctrl_trials = 5000
    ctrl_acc = 0
    ctrl_total = 0
    rng_ctrl = random.Random(MASTER_SEED + 30050)
    for _ in range(ctrl_trials):
        ctrl_total += 1
        if aggregate_pass(triv, [0, 1, 2], 90, rng_ctrl):
            ctrl_acc += 1
    for _ in range(ctrl_trials):
        ctrl_total += 1
        allp = all(aggregate_pass(triv, [0, 1, 2], 90, rng_ctrl) for _k in range(3))
        if allp:
            ctrl_acc += 1
    for _ in range(ctrl_trials):
        ctrl_total += 1
        anyp = any(aggregate_pass(triv, [0, 1, 2], 90, rng_ctrl) for _k in range(3))
        if anyp:
            ctrl_acc += 1
    for _ in range(ctrl_trials):
        ctrl_total += 1
        # resample-until-pass on trivial residual: accepted on first draw
        if aggregate_pass(triv, [0, 1, 2], 90, rng_ctrl):
            ctrl_acc += 1
    false_rej = ctrl_total - ctrl_acc
    ok_ctrl = (false_rej == 0)
    all_ok = all_ok and ok_ctrl
    emit("   all-trivial controls (D=90, exps=[0,0,0]): single/AND-3/OR-3/resample protocols, "
         "%d trials, accepts=%d, false rejects=%d, %s." %
         (ctrl_total, ctrl_acc, false_rej, "PASS" if ok_ctrl else "FAIL"))

    # Selection-biased localization when a root failure is detected.
    # D=90, idx 0: order-2 residual 45; idx 1: trivial; idx 2: order-3 residual 30.
    # Root passes falsely with prob 1/6 (h=6), retried until failure.
    # Exact conditional location distribution: P(return 0)=3/5, P(return 2)=2/5,
    # P(return 1)=0; expected root passes 1/5, both-pass retries 2/5 per trial.
    sel_trials = 1500
    rng_sel = random.Random(MASTER_SEED + 30060)
    exps_sel = [45, 0, 30]
    D_sel = 90
    root_passes = 0
    tests_total = 0
    loc_counter = Counter()
    both_total = 0
    child_total = 0
    for _ in range(sel_trials):
        st = {"tests": 0, "both_pass": 0, "child_false": 0}
        while True:
            st["tests"] += 1
            if not aggregate_pass(exps_sel, [0, 1, 2], D_sel, rng_sel):
                break
            root_passes += 1
        idx = localize_node(exps_sel, D_sel, [0, 1, 2], rng_sel, st)
        tests_total += st["tests"]
        both_total += st["both_pass"]
        child_total += st["child_false"]
        loc_counter[idx] += 1
        assert exps_sel[idx] % D_sel != 0
    p0 = loc_counter[0] / sel_trials
    p2 = loc_counter[2] / sel_trials
    p1 = loc_counter[1] / sel_trials
    exp0 = 3.0 / 5.0
    sig0 = math.sqrt(exp0 * (1 - exp0) / sel_trials)
    ok_sel = (loc_counter[1] == 0) and (abs(p0 - exp0) <= 5 * sig0 + 0.01)
    all_ok = all_ok and ok_sel
    emit("   localization selection bias (D=90, len=3, residuals: idx0 order-2, idx1 trivial, idx2 order-3):")
    emit("     trials=%d, root false passes=%d (exact mean/trial=0.200, sim=%.3f), both-pass retries/trial=%.3f (exact 0.400)," %
         (sel_trials, root_passes, root_passes / sel_trials, both_total / sel_trials))
    emit("     observed false child accepts/trial=%.3f, avg aggregate tests/trial=%.2f (incl. root retries)" %
         (child_total / sel_trials, tests_total / sel_trials))
    emit("     returned index distribution: idx0=%d (%.4f; exact 3/5=0.6000), idx1=%d (%.4f; exact 0), idx2=%d (%.4f; exact 2/5=0.4000), %s" %
         (loc_counter[0], p0, loc_counter[1], p1, loc_counter[2], p2,
          "PASS" if ok_sel else "FAIL"))
    emit("     all returned indices are genuinely nontrivial (one-sided soundness); the identity of")
    emit("     the returned witness is selection-biased by component order and test order.")
    return {
        "protocol_rows": len(rows) + 1,
        "trials": trials * (len(rows) - 1) + adv_trials + ctrl_total,
        "all_ok": all_ok,
        "sel_trials": sel_trials,
        "sel_p0": p0,
        "sel_p2": p2,
        "sel_root_passes": root_passes,
    }


# ============================================================================
# Localization helpers (also used in Part 3 selection-bias test)
# ============================================================================

def localize_node(exps, D, idxs, rng, stats):
    """Binary splitting on idxs known (certified) to contain a nonzero residual.

    Every aggregate test uses fresh independent uniform coefficients mod D.
    A failed test certifies that its subset contains a nonzero residual.
    If both children pass, retry the node with fresh randomness.
    stats keys: tests, both_pass, child_false.
    """
    if len(idxs) == 1:
        return idxs[0]
    mid = len(idxs) // 2
    left = idxs[:mid]
    right = idxs[mid:]
    while True:
        ok_l = aggregate_pass(exps, left, D, rng)
        stats["tests"] += 1
        if not ok_l:
            return localize_node(exps, D, left, rng, stats)
        if any(exps[i] % D != 0 for i in left):
            stats["child_false"] += 1
        ok_r = aggregate_pass(exps, right, D, rng)
        stats["tests"] += 1
        if not ok_r:
            return localize_node(exps, D, right, rng, stats)
        if any(exps[i] % D != 0 for i in right):
            stats["child_false"] += 1
        stats["both_pass"] += 1


# ============================================================================
# PART 4: full protocol (t root batches + localization) on composite moduli
# ============================================================================

def full_protocol_trial(exps, D, t, rng):
    n = len(exps)
    all_idxs = list(range(n))
    st = {"tests": 0, "root_passes": 0, "both_pass": 0, "child_false": 0}
    failed = False
    for _ in range(t):
        st["tests"] += 1
        if not aggregate_pass(exps, all_idxs, D, rng):
            failed = True
            break
        st["root_passes"] += 1
    if not failed:
        return "false_accept", None, st
    idx = localize_node(exps, D, all_idxs, rng, st)
    return "located", idx, st


def run_localization_tests(rng):
    emit("")
    emit("4. Full protocol on composite moduli: t fresh uniform root batches;")
    emit("   if all t pass -> accepted (false accept if residual nonzero);")
    emit("   if any fails -> binary-splitting localization with fresh coefficients;")
    emit("   both-child-pass retries; returned singleton certified by a failed test.")
    scenarios = [
        ("S1 mixed 2,3,5", 90, 8, [(0, 45), (3, 30), (5, 18)], 300),
        ("S2 mixed 2,3,5,7", 210, 16, [(1, 105), (4, 70), (9, 42), (13, 30)], 300),
        ("S3 3^4/5^2/2", 4050, 8, [(0, 1350), (4, 162), (6, 2025)], 300),
        ("S4 mixed 3,5", 45, 8, [(1, 15), (6, 9)], 300),
        ("S5 mixed 2,3 len16", 6, 16, [(2, 3), (11, 2)], 300),
        ("S6 order-2 only", 90, 8, [(4, 45)], 300),
    ]
    emit("")
    emit("%-20s %-4s %-4s %-5s %-7s %-11s %-9s %-8s %-8s %-7s %-8s %-7s %-7s %s" %
         ("scenario", "D", "len", "t", "h", "false_acc", "exact_fa", "recovered", "wrong",
          "root_ps", "both_ret", "ch_false", "avg_tst", "returned_index_dist"))
    total_protocol_trials = 0
    total_false_accepts = 0
    total_exact_fa = 0.0
    total_recovered = 0
    total_wrong = 0
    total_root_passes = 0
    total_retries = 0
    total_child_false = 0
    total_tests = 0
    total_located = 0
    for si, (name, D, length, nonzero, trials) in enumerate(scenarios):
        exps = [0] * length
        for pos, val in nonzero:
            exps[pos] = val % D
        h = subgroup_order(exps, D)
        for t in (1, 2):
            local_rng = random.Random(MASTER_SEED + 40000 + 100 * si + t)
            fa = 0
            rec = 0
            wrong = 0
            root_ps = 0
            both = 0
            chf = 0
            tests = 0
            counter = Counter()
            for _ in range(trials):
                status, idx, st = full_protocol_trial(exps, D, t, local_rng)
                tests += st["tests"]
                both += st["both_pass"]
                chf += st["child_false"]
                if status == "false_accept":
                    fa += 1
                else:
                    root_ps += st["root_passes"]
                    rec += 1
                    if exps[idx] % D == 0:
                        wrong += 1
                    else:
                        counter[idx] += 1
            exact_fa = (1.0 / h) ** t
            total_protocol_trials += trials
            total_false_accepts += fa
            total_exact_fa += trials * exact_fa
            total_recovered += rec
            total_wrong += wrong
            total_root_passes += root_ps
            total_retries += both
            total_child_false += chf
            total_tests += tests
            total_located += rec
            dist_str = ",".join("%d:%d" % (k, counter[k]) for k in sorted(counter))
            emit("%-20s %-4d %-4d %-5d %-7d %-11s %-9.6g %-8d %-8d %-7d %-8d %-7d %-7.2f %s" %
                 (name, D, length, t, h, "%d/%d" % (fa, trials), exact_fa,
                  rec, wrong, root_ps, both, chf, tests / trials, dist_str))
    emit("")
    emit("   Totals: %d protocol trials, %d located/recovered, %d wrong locations (must be 0), "
         "%d false accepts (sum exact expectation %.2f)," %
         (total_protocol_trials, total_recovered, total_wrong,
          total_false_accepts, total_exact_fa))
    emit("   %d root batch passes observed in recovered trials before a later rejecting batch "
         "(root false accepts inside recovered trials), %d both-child-pass retries, "
         "%d observed false child accepts, %d aggregate tests total (avg %.2f)." %
         (total_root_passes, total_retries, total_child_false, total_tests,
          total_tests / total_protocol_trials))
    ok_loc = (total_wrong == 0) and (total_recovered > 0)
    emit("   One-sided soundness of returned location and recovery from rejection: %s." %
         ("PASS" if ok_loc else "FAIL"))

    # All-trivial control: every root batch passes, no localization, no false rejects.
    triv_trials = 2000
    triv_exps = [0] * 8
    ctrl_acc = 0
    ctrl_rej = 0
    ctrl_tests = 0
    rng_ctrl = random.Random(MASTER_SEED + 49999)
    for t in (1, 2):
        for _ in range(triv_trials):
            status, idx, st = full_protocol_trial(triv_exps, 90, t, rng_ctrl)
            ctrl_tests += st["tests"]
            if status == "false_accept":
                ctrl_acc += 1
            else:
                ctrl_rej += 1
    ok_ctrl = (ctrl_rej == 0)
    emit("   All-trivial control (D=90, len=8, t=1 and t=2, %d trials each): accepts=%d, "
         "false rejects=%d, aggregate tests=%d (exactly %d expected), %s." %
         (triv_trials, ctrl_acc, ctrl_rej, ctrl_tests, triv_trials * 3,
          "PASS" if ok_ctrl else "FAIL"))
    return {
        "trials": total_protocol_trials,
        "recovered": total_recovered,
        "wrong": total_wrong,
        "false_accepts": total_false_accepts,
        "expected_false_accepts": total_exact_fa,
        "root_passes": total_root_passes,
        "retries": total_retries,
        "child_false": total_child_false,
        "tests": total_tests,
        "all_ok": ok_loc and ok_ctrl,
        "trivial_trials": 2 * triv_trials,
        "trivial_false_rejects": ctrl_rej,
    }


# ============================================================================
# PART 5: cost accounting and stopping rule
# ============================================================================

def pippenger_gm(m, ell, w):
    nw = (ell + w - 1) // w
    bucket = (1 << w) - 1
    return nw * (m + 2 * bucket + w) + 3 * ell, nw


def best_pip(m, ell):
    best = None
    for w in range(1, min(ell, 30) + 1):
        gm, nw = pippenger_gm(m, ell, w)
        if best is None or gm < best[0]:
            best = (gm, w, nw)
    return best


def run_cost_accounting():
    emit("")
    emit("5. Cost accounting (operation-count model; no runtime or practicality claim)")
    emit("   Units: expected group multiplications (gm) with binary exponentiation ~1.5*ell per exp.")
    emit("   ell=log2 D bits, m=#indices, eS=log2 S where S=small-prime part (primes <= B) of D.")
    emit("")
    emit("   Cost ledger items:")
    emit("   (a) Known order info: D is known to divide L; in the preprint primes of L exceed 2q")
    emit("       (parameters.tex strips S_0, full prime powers at primes <=2q, by trial division).")
    emit("       So for D|L: l_min(D)>2q, S=1, no extra trial division or factorization is needed for")
    emit("       the uniform bound 1/l_min(D) <= 1/(2q).")
    emit("   (b) CRT decomposition/factorization: full factorization of D (or L) not done; not needed")
    emit("       for the full aggregate check or for bound 1/l_min(D) if a lower bound on primes of D")
    emit("       is known. To isolate weak components, trial division by primes <= B=ceil(1/eps)")
    emit("       costs O(B) trial divisions (pi(B) primes) and yields S; the unfactored cofactor")
    emit("       D/S has all prime factors >B. Full factorization of L is not known polynomial-time")
    emit("       here; if soundness requires it, added decomposition may dominate (STOP).")
    emit("   (c) Exponentiation:")
    emit("       existing deterministic adaptive per-z test: 2m exps = ~3*m*ell gm, exact failed z;")
    emit("       existing Las Vegas check (randomized.tex): build v (~1.5*m*ell) + m checks")
    emit("         (~1.5*m*ell) = ~3*m*ell gm + O(m) gcds on ell-bit scalars; exact, no factorization;")
    emit("       naive single uniform batch on D: ~1.5*m*ell + 3*ell gm (m exps for prod + 2 exps);")
    emit("       Pippenger single batch (optimal w): nw*(m+2*(2^w-1)+w)+3*ell gm, nw=ceil(ell/w);")
    emit("       deterministic small-part check on S: precompute W_z=V_z^{D/S} once per modulus")
    emit("         = ~1.5*m*(ell-eS) gm (0 if eS=0 or eS=ell), then per candidate test")
    emit("         W_w^{beta_z}=W_z^{beta_w} all z = 2m exps mod S = ~3*m*eS gm, exact failed z.")
    emit("   (d) Random coefficients: uniform batch needs m*ell random bits + m scalar mults mod D;")
    emit("       t repeats need t*m*ell bits; localization adds fresh bits on shrinking subsets")
    emit("       ~1.5*m*ell total over levels (~5.15e10 bits at paper scale m=2^27, ell=256).")
    emit("       Forcing units needs rejection/gcd sampling and still biases parity;")
    emit("       one shared r saves random bits (ell bits) but can make failure probability 1.")
    emit("   (e) Repeated checks: t independent batches cost t*batch_gm and give failure (1/h)^t;")
    emit("       OR/any-of-T selection gives 1-(1-1/h)^T; resample-until-pass gives failure 1.")
    emit("   (f) Deterministic small-component verification with S=D is the full exact per-z test;")
    emit("       then small_check = 3*m*ell = exact cost, and adding any batch is pure overhead (STOP).")
    emit("   (g) Recovery/resampling: on a failed batch, binary splitting needs O(log m) aggregate")
    emit("       tests with fresh coefficients; C10 localization model adds ~1.7x one batch in gm")
    emit("       and ~20x table reads; root false accepts / both-child-pass retries add tests;")
    emit("       false intermediate acceptance in adaptive certificates needs exact fallback+rollback.")
    emit("")

    # Table 1: small/medium models
    emit("   Table 5.1: small/medium parameter model (t=1 uniform batch; deterministic small part S)")
    emit("   batch_gm = min(naive, best Pippenger); precomp counts 0 if eS=0 or eS=ell;")
    emit("   total_Ncinf = batch_gm+small_check (amortized precomp); total_Nc1 adds full precomp")
    emit("   (one candidate at this modulus).  Ratios are exact_gm/total.")
    emit("   %-5s %-4s %-5s %-11s %-11s %-12s %-10s %-10s %-11s %-11s %-7s %-7s %s" %
         ("m", "ell", "eS", "exact_gm", "naive_batch", "batch_best", "small_chk",
          "precomp", "total_inf", "total_Nc1", "r_inf", "r_Nc1", "verdict"))
    for (m, ell) in ((64, 32), (256, 64)):
        exact = int(3 * m * ell)
        naive = int(1.5 * m * ell + 3 * ell)
        pip, wp, nwp = best_pip(m, ell)
        if pip < naive:
            batch_gm = pip
            bmode = "pip(w=%d)" % wp
        else:
            batch_gm = naive
            bmode = "naive"
        for eS in (0, ell // 4, ell // 2, 3 * ell // 4, ell):
            small = int(3 * m * eS)
            precomp = 0 if (eS == 0 or eS == ell) else int(1.5 * m * (ell - eS))
            tot_inf = batch_gm + small
            tot_nc1 = tot_inf + precomp
            r_inf = exact / tot_inf
            r_nc1 = exact / tot_nc1
            if eS == ell:
                verdict = "S=D: check IS exact; batch overhead -> STOP"
            elif tot_inf >= exact:
                verdict = "total_inf>=exact: deterministic exact cheaper -> STOP"
            elif tot_nc1 >= exact:
                verdict = "gain only after precomp amortization (Nc>1)"
            else:
                verdict = "beats exact in gm only (reads/random/localization extra)"
            emit("   %-5d %-4d %-5d %-11d %-11d %-12s %-10d %-10d %-11d %-11d %-7.3f %-7.3f %s" %
                 (m, ell, eS, exact, naive, bmode, small, precomp, tot_inf, tot_nc1,
                  r_inf, r_nc1, verdict))
    emit("")

    # Table 2: paper-scale parameter arithmetic
    emit("   Table 5.2: paper-scale parameter arithmetic illustration (v1.3 basic params;")
    emit("   d=512, s=16384, q=2^28, m~2^27, ell=256; arithmetic only, no end-to-end claim)")
    m = 1 << 27
    ell = 256
    exact = 3 * m * ell
    naive = int(1.5 * m * ell) + 3 * ell
    pip, wp, nwp = best_pip(m, ell)
    emit("   exact per-z / Las Vegas: ~%d gm (%.3e); naive batch: ~%d gm (%.3e);" %
         (exact, exact, naive, naive))
    emit("   best Pippenger batch: w=%d, nw=%d, ~%d gm (%.3e), %.1fx fewer gm than exact;" %
         (wp, nwp, pip, pip, exact / pip))
    emit("   batch reads: %d (%.1fx one table scan) streaming one window at a time; random bits: %d (%.2f Gbit)." %
         (m * nwp, nwp, m * ell, m * ell / 1e9))
    emit("   %-5s %-10s %-11s %-10s %-11s %-11s %-11s %-11s %-7s %-7s %s" %
         ("eS", "small_chk", "precomp", "batch_pip", "total_inf", "total_Nc1",
          "r_inf", "r_Nc1", "w", "nw", "verdict"))
    for eS in (0, 32, 128, 256):
        small = int(3 * m * eS)
        precomp = 0 if (eS == 0 or eS == ell) else int(1.5 * m * (ell - eS))
        tot_inf = pip + small
        tot_nc1 = tot_inf + precomp
        if eS == ell:
            verdict = "S=D: check IS exact; batch adds cost -> STOP"
        elif tot_inf >= exact:
            verdict = "total_inf>=exact: exact deterministic cheaper -> STOP"
        elif tot_nc1 >= exact:
            verdict = "gain only with Nc>1 (precomp amortized)"
        else:
            verdict = "beats exact in gm only"
        emit("   %-5d %-10d %-11d %-10d %-11d %-11d %-11.3g %-11.3g %-7d %-7d %s" %
             (eS, small, precomp, pip, tot_inf, tot_nc1,
              exact / tot_inf, exact / tot_nc1, wp, nwp, verdict))
    emit("")
    # D|L special case and repeated-check arithmetic
    q_paper = 1 << 28
    B_paper = 2 * q_paper
    logB = math.log2(B_paper)
    t80 = math.ceil(80 / logB)
    emit("   Preprint special case D|L (odd D, all primes of D > 2q, S=1):")
    emit("     lower bound B=2q=2^29 gives single-batch failure <= 1/(2q)=2^-29=%.3e without factorization." %
         (1.0 / B_paper))
    emit("     for target eps=2^-80, t=ceil(80/log2(2q))=%d fresh uniform batches give failure <= 2^-(29*%d)=2^-%d." %
         (t80, t80, 29 * t80))
    emit("     naive batch repeated t=%d costs ~%d gm (%.3e) vs exact ~%d gm -> %.2fx (worse: STOP naive repeats);" %
         (t80, t80 * naive, t80 * naive, exact, t80 * naive / exact))
    emit("     Pippenger batch repeated t=%d costs ~%d gm (%.3e) -> %.1fx fewer gm, but t x reads/random bits." %
         (t80, t80 * pip, t80 * pip, exact / (t80 * pip)))
    emit("     if D has l_min=2 and no deterministic small check: t=80 batches required for eps=2^-80;")
    emit("     naive 80 batches cost %.1fx exact, Pippenger 80 batches cost %.1fx exact (plus reads) -> STOP." %
         (80 * naive / exact, 80 * pip / exact))
    emit("     trial division to B=2q=2^29 scans ~5.4e8 integers (~2.7e7 primes); this is already part of")
    emit("     S_0 extraction in parameters.tex and has zero marginal cost for D|L; full factorization of L")
    emit("     is not required by the preprint and is not known in polynomial time (would trigger STOP).")
    emit("")
    # localization extra arithmetic at paper scale
    loc_gm = 0
    s = m // 2
    levels = 0
    while s >= 1:
        pip_s, _w, _nw = best_pip(max(1, s), ell)
        naive_s = int(1.5 * s * ell + 3 * ell)
        loc_gm += int(1.5 * min(pip_s, naive_s))
        s //= 2
        levels += 1
    emit("   Localization extra (C10-style geometric subsets, %d levels, ~1.5 tests/level):" % levels)
    emit("     ~%d gm (%.3e) = %.2fx one Pippenger batch, %.2fx exact per-z test;" %
         (loc_gm, loc_gm, loc_gm / pip, loc_gm / exact))
    emit("     extra fresh random bits ~%.3e (1.5*m*ell), extra table reads ~O(20x) table scans;" %
         (1.5 * m * ell))
    emit("     each accepted correct candidate still needs an exact per-z/Las Vegas certificate unless")
    emit("     Monte Carlo error is accepted, in which case intermediate false accepts need rollback.")
    return {
        "paper_m": m,
        "paper_ell": ell,
        "paper_exact_gm": exact,
        "paper_naive_gm": naive,
        "paper_pip_gm": pip,
        "paper_pip_w": wp,
        "paper_pip_nw": nwp,
        "paper_t80": t80,
        "paper_loc_gm": loc_gm,
    }


# ============================================================================
# Main
# ============================================================================

def main():
    rng = random.Random(MASTER_SEED)
    emit("c11 component-aware randomized verification toy diagnostics")
    emit("deterministic seeded, stdlib only; master seed = %d" % MASTER_SEED)
    emit("model: E_z=V_w^{beta_z} V_z^{-beta_w}=g^{e_z} in cyclic C_D; batch check prod E_z^{r_z}=1")
    emit("scope: tiny composite moduli D<=4050; no O(n^(1/3)), no ECDLP or practical claim")
    u = run_uniform_component_table(rng)
    s = run_stress_tables(rng)
    a = run_adaptive_bias_tests(rng)
    l = run_localization_tests(rng)
    c = run_cost_accounting()
    section("FINAL SUMMARY")
    emit("Part 1 uniform component theorem: %d cases, nontrivial trials=%d (accepts=%d), "
         "trivial controls=%d (false rejects=%d), exhaustive checks=%d (%d tuples), all PASS=%s." %
         (u["cases"], u["nontrivial_trials"], u["nontrivial_accepts"],
          u["trivial_trials"], u["false_rejects"], u["exhaustive_cases"],
          u["exhaustive_tuples"], u["all_ok"]))
    emit("Part 2 coefficient-law stress: %d cases, %d simulated trials, exact-vs-sim PASS=%s "
         "(covers truncated, unit-only, correlated, pairwise, parity-biased, non-generator residuals)." %
         (s["rows"], s["trials"], s["all_ok"]))
    emit("Part 3 adaptive bias/controls: protocols+adversary+trivial controls PASS=%s; "
         "localization selection bias trials=%d, P(idx0 order-2)=%.4f (exact 0.6000), "
         "P(idx2 order-3)=%.4f (exact 0.4000), root false passes=%d." %
         (a["all_ok"], a["sel_trials"], a["sel_p0"], a["sel_p2"], a["sel_root_passes"]))
    emit("Part 4 localization/recovery: %d protocol trials, recovered=%d, wrong=%d, "
         "false accepts=%d (expected %.2f), both-pass retries=%d, false child accepts=%d, "
         "avg tests=%.2f; trivial control false rejects=%d; PASS=%s." %
         (l["trials"], l["recovered"], l["wrong"], l["false_accepts"],
          l["expected_false_accepts"], l["retries"], l["child_false"],
          l["tests"] / l["trials"], l["trivial_false_rejects"], l["all_ok"]))
    emit("Part 5 cost model: paper-scale m=2^27, ell=256: exact~%.3e gm, naive batch~%.3e gm, "
         "Pippenger(w=%d,nw=%d)~%.3e gm (%.1fx fewer gm); D|L t=%d for eps=2^-80; "
         "localization extra~%.3e gm." %
         (c["paper_exact_gm"], c["paper_naive_gm"], c["paper_pip_w"],
          c["paper_pip_nw"], c["paper_pip_gm"],
          c["paper_exact_gm"] / c["paper_pip_gm"], c["paper_t80"],
          c["paper_loc_gm"]))
    emit("VERDICT: component-aware uniform theorem holds exactly (1/|H|=prod 1/h_i); truncated, "
         "correlated, unit-only, parity-biased, adaptive-residual and resample-until-pass laws")
    emit("         can make failure probability 1 (or 0); deterministic small-prime-part verification "
         "with threshold B=1/eps fixes the weak-component gap without factoring the large cofactor;")
    emit("         if S covers D (check equals exact test), if repeats exceed exact cost, or if full "
         "factorization is required, STOP: deterministic adaptive per-z or Las Vegas check is cheaper.")
    elapsed = time.perf_counter() - T_START
    emit("Total internal runtime: %.3f s" % elapsed)


if __name__ == "__main__":
    main()
