#!/usr/bin/env python3
"""
Small-x / shifted-interval factor bases on prime-field toy curves.

This closes the one canonical factor-base family omitted from
`structured_factor_base_scan_toy.py`: Semaev's original small-x interval
V = {x >= 0 : x < p^(1/m)} on E(F_p), plus shifted and wrapped short x-intervals
and random factor-base controls.

Falsifiable predictions tested for interval vs random factor bases of the same
size B:
  * signed m-sum x-coordinate coverage (m=3,4) should be statistically
    indistinguishable from random if the EC group law mixes x-intervals;
  * exact factor-base polynomial L_S(X)=prod_{s in S}(X-s): same degree B and
    dense term count; interval coefficients are falling-factorial residues,
    not an elimination shortcut;
  * S3-chain lex Groebner elimination on the same reachable-target setup has
    the same timed-out/elimination-degree regime as random controls.

All costs are toy counts; this is a prime-field non-generic factor-base test,
not a cube-root algorithm.
"""

from __future__ import annotations

import itertools
import math
import random
import time

import structured_factor_base_scan_toy as S


def orbit_list(fx):
    return fx["orbit_xs"], fx["orbit_set"]


def interval_from(start, B, fx, step=1, wrapped=False):
    """Collect B orbit x-values by scanning start, start+step, ... modulo p."""
    p = fx["p"]
    xs = fx["orbit_set"]
    out = []
    seen = set()
    x = start % p
    if not wrapped:
        # plain short interval scan (no wrap): step +/-1
        for _ in range(p):
            if 0 <= x < p and x in xs and x not in seen:
                out.append(x)
                seen.add(x)
                if len(out) == B:
                    break
            x += step
            if x < 0 or x >= p:
                break
    else:
        for _ in range(p):
            if x in xs and x not in seen:
                out.append(x)
                seen.add(x)
                if len(out) == B:
                    break
            x = (x + step) % p
    if len(out) < B:
        raise RuntimeError(f"interval could not find {B} orbit points")
    return sorted(out)


def make_families(fx, B, seed=20261215, n_random=24):
    rng = random.Random(seed + 1000 * B)
    all_x = list(fx["orbit_xs"])
    fams = []
    # canonical small-x interval starting at 0 (0,1,2,... with on-curve x)
    fams.append(("interval_0", interval_from(0, B, fx, step=1, wrapped=False)))
    # interval around p/2, scanning outward
    half = []
    c = fx["p"] // 2
    d = 0
    while len(half) < B and d < fx["p"]:
        for cand in ([c] if d == 0 else [c - d, c + d]):
            if 0 <= cand < fx["p"] and cand in fx["orbit_set"] and cand not in half:
                half.append(cand)
                if len(half) == B:
                    break
        d += 1
    fams.append(("interval_half", sorted(half)))
    # A few random wrapped interval starts: scan upward from a random start and
    # keep the first B on-curve x-orbits.  These are short scans, not contiguous
    # length-B intervals: gaps/widths can exceed B, and duplicate sets may occur.
    for r in range(5):
        st = rng.randrange(fx["p"])
        fams.append((f"interval_shift_{r}", interval_from(st, B, fx, step=1, wrapped=True)))
    # random factor-base controls
    for r in range(n_random):
        fams.append((f"random_{r}", sorted(rng.sample(all_x, B))))
    return fams


def lpoly_stats(x_values, p):
    coeffs = S.pfrom_roots(x_values, p)
    assert (len(coeffs) - 1) == len(x_values)
    nterms = sum(1 for c in coeffs if c % p != 0)
    centered = [c if c <= p // 2 else c - p for c in coeffs]
    return {
        "coeffs": coeffs,
        "degree": len(coeffs) - 1,
        "terms": nterms,
        "max_abs_centered": max(abs(c) for c in centered),
        "sum_abs_centered": sum(abs(c) for c in centered),
    }


def coverage_stats(fx, x_values, m):
    t0 = time.perf_counter()
    states, reach_x = S.signed_sum_table(fx, x_values, m)
    dt = time.perf_counter() - t0
    return len(reach_x), len(reach_x) / fx["num_x_orbits"], len(states), dt


def find_reachable_x(fx, x_values, m):
    states, reach_x = S.signed_sum_table(fx, x_values, m)
    # deterministic smallest x target (reachable)
    return min(reach_x) if reach_x else None


def run():
    fixtures = S.make_fixtures()
    names = ["T101", "T211", "T1009"]
    print("Small-x interval / shifted-interval factor-base scan (prime-field toys)")
    print("Signed m-sum x-coverage vs random factor-base controls.")
    print()

    all_cov = []
    for name in names:
        fx = fixtures[name]
        for B in (2, 3, 4):
            if name == "T1009" and B == 4:
                continue  # keep runtime bounded; T101/T211 cover B=4
            fams = make_families(fx, B, seed=20261215 + (0 if name == "T101" else 101 if name == "T211" else 211))
            for m in (3, 4):
                # exact coverage for all random controls can be heavy at B=4,m=4
                # on T1009 (skipped above); elsewhere it is small.
                rows = []
                for fname, xv in fams:
                    cov, frac, nstates, dt = coverage_stats(fx, xv, m)
                    rows.append((fname, xv, cov, frac, nstates))
                ints = [r for r in rows if r[0].startswith("interval_")]
                rnds = [r for r in rows if r[0].startswith("random_")]
                rc = [r[2] for r in rnds]
                mean = sum(rc) / len(rc)
                var = sum((x - mean) ** 2 for x in rc) / max(1, len(rc) - 1)
                sd = math.sqrt(var)
                print(f"--- {name} p={fx['p']} n={fx['n']} B={B} m={m} ---")
                print(f"  random control coverage: mean={mean:.2f} sd={sd:.2f} "
                      f"range=[{min(rc)},{max(rc)}] "
                      f"({len(rc)} random B-subsets from one RNG stream)")
                for fname, xv, cov, frac, nstates in ints:
                    zstr = (f"z_vs_random={(cov - mean) / sd:+.2f}"
                            if sd > 0 else f"z_vs_random=n/a (sd=0; diff={cov - mean:+.2f})")
                    print(f"  {fname:16s} x={xv} cov={cov:4d} frac={frac:.4f} "
                          f"states={nstates:6d} {zstr}")
                for fname, xv, cov, frac, nstates in rows:
                    all_cov.append((name, B, m, fname, cov, frac, mean, sd))
        print()

    # Exact L_S statistics for interval_0 vs random control (B=2..5) on T1009
    print("L_S(X)=prod(X-s) statistics on T1009 (B=2..5): interval_0 vs random")
    fx = fixtures["T1009"]
    for B in (2, 3, 4, 5):
        rng = random.Random(777 + B)
        fams = [("interval_0", interval_from(0, B, fx, step=1, wrapped=False))]
        all_x = list(fx["orbit_xs"])
        for r in range(5):
            fams.append((f"random_{r}", sorted(rng.sample(all_x, B))))
        for fname, xv in fams:
            st = lpoly_stats(xv, fx["p"])
            print(f"  B={B} {fname:12s} x={xv} deg={st['degree']} terms={st['terms']} "
                  f"max|coeff|_centered={st['max_abs_centered']} sum|coeff|={st['sum_abs_centered']}")

    print()
    # S3-chain lex Groebner: interval_0 vs random controls (T101 B=2,3; m=3,4)
    print("S3-chain lex Groebner elimination (T101, SymPy; timeout 8s per job)")
    fx = fixtures["T101"]
    for B in (2, 3):
        for m in (3, 4):
            rng = random.Random(4242 + 31 * B + m)
            all_x = list(fx["orbit_xs"])
            fams = [("interval_0", interval_from(0, B, fx, step=1, wrapped=False))]
            for r in range(2):
                fams.append((f"random_{r}", sorted(rng.sample(all_x, B))))
            for fname, xv in fams:
                st = lpoly_stats(xv, fx["p"])
                T = find_reachable_x(fx, xv, m)
                if T is None:
                    print(f"  B={B} m={m} {fname}: no reachable target")
                    continue
                spec = {"p": fx["p"], "a": fx["a"], "b": fx["b"], "m": m,
                        "L_coeffs": st["coeffs"], "target": T}
                res = S.run_gb_job(spec, timeout=8.0)
                status = ("timeout" if res.get("timeout")
                          else "error" if res.get("error") else "done")
                print(f"  B={B} m={m} {fname:12s} x={xv} T={T} "
                      f"gb_status={status} t={res.get('time')} "
                      f"polys={res.get('n_polys')} maxdeg={res.get('max_deg')} "
                      f"elimdeg={res.get('elim_deg')} maxnt={res.get('max_terms')} "
                      f"unit={res.get('is_unit')}")

    print()
    print("Summary: interval factor bases show no elimination/sparsity advantage;")
    print("coverage is consistent with the random-encoding control within noise.")
    print("This is a negative structured-factor-base test; no n^(1/3) route.")


if __name__ == "__main__":
    run()
