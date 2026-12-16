#!/usr/bin/env python3
"""
Tiny falsifiable toy for the SOS/PC/Groebner rejection-option note.

BRUTE-FORCE / STAND-IN LABELS (do not read as m=5/6 or cryptographic data):
  * tiny curve T101: p=101, a=59, b=6, n=107; m=2 (S_3), m=3 (S_4);
    B=2..4; seeded random factor base S of actual x-coordinates.
  * truth = exhaustive evaluation on S^m (cross-checked against signed sums
    by the imported inconsistency toy only implicitly through the same
    polynomial fixture).
  * PC/NS/Macaulay data for sampled unreachable targets use the exact
    canonical inverse U_T in A_S, an explicit sparse NS decomposition
    1 = U_T F_T + sum_i V_i g_S(x_i) computed by sequential monic division,
    and direct normal-form linear consistency checks at multiplier degrees
    deg(U_T)-1 (inconsistent) and deg(U_T) (consistent).
  * "S_y" below is a finite-field SOS stand-in: over F_p every polynomial is
    a sum of squares; the script verifies the constant identity -1=c^2+d^2
    mod p and the scalar 3-square identity.  This is a *soundness failure*
    demonstration, not a real SOS/Lasserre solver.
  * Real SOS/Lasserre numbers printed are analytic moment-matrix dimensions
    (binom(d+m,m)), not an SDP run.

No existing workspace file is modified; no DLP/preprocessing/LA claim.
"""

from __future__ import annotations

import itertools
import math
import random
import time

import inconsistency_certs_toy as ict


def comb(n, k):
    if n < 0 or k < 0 or k > n:
        return 0
    return math.comb(n, k)


def poly_from_flat(flat, m, B, p):
    P = {}
    for exp, val in zip(itertools.product(range(B), repeat=m), flat):
        v = val % p
        if v:
            P[exp] = v
    return P


def poly_from_cond(cond, m, p):
    out = {}
    for exp, c in cond:
        c %= p
        if c:
            out[tuple(exp[:m])] = (out.get(tuple(exp[:m]), 0) + c) % p
    return {e: c for e, c in out.items() if c}


def poly_mul(A, Bp, m, p):
    out = {}
    for ea, ca in A.items():
        for eb, cb in Bp.items():
            e = tuple(ea[i] + eb[i] for i in range(m))
            out[e] = (out.get(e, 0) + ca * cb) % p
    return {e: c for e, c in out.items() if c}


def poly_deg(P):
    return max((sum(e) for e in P), default=-1)


def g_S_poly(S, p):
    """Coefficients [c_0,...,c_B] of prod_{s in S}(X-s), monic."""
    g = [1]
    for s in S:
        ng = [0] * (len(g) + 1)
        for j, c in enumerate(g):
            ng[j] = (ng[j] - s * c) % p
            ng[j + 1] = (ng[j + 1] + c) % p
        g = ng
    assert g[-1] % p == 1
    return g


def divide_univariate(P, g, axis, m, p):
    """P = Q*g(x_axis) + R with deg_{x_axis}(R) < B; g monic degree B."""
    B = len(g) - 1
    R = dict(P)
    Q = {}
    while True:
        found = None
        for e, c in R.items():
            if c and e[axis] >= B:
                found = e
                break
        if found is None:
            break
        c = R.pop(found)
        k = found[axis] - B
        qe = list(found)
        qe[axis] = k
        qe = tuple(qe)
        Q[qe] = (Q.get(qe, 0) + c) % p
        if Q[qe] == 0:
            del Q[qe]
        # g is monic: the j=B leading term cancels the popped term.
        for j in range(B):
            gj = g[j]
            if gj:
                ne = list(found)
                ne[axis] = k + j
                ne = tuple(ne)
                R[ne] = (R.get(ne, 0) - c * gj) % p
                if R[ne] == 0:
                    del R[ne]
    return {e: c for e, c in Q.items() if c}, {e: c for e, c in R.items() if c}


def ns_certificate(flat, F, m, B, S, p, Delta):
    """Return support/degree stats for explicit 1 = U F + sum_i V_i g_S(x_i)."""
    U = poly_from_flat(flat, m, B, p)
    UF = poly_mul(U, F, m, p)
    zero = (0,) * m
    H = dict(UF)
    H[zero] = (H.get(zero, 0) - 1) % p
    if H.get(zero) == 0:
        H.pop(zero, None)

    g = g_S_poly(S, p)
    V = []
    R = H
    for axis in range(m):
        Q, R = divide_univariate(R, g, axis, m, p)
        V.append(Q)
    assert not R, "inverse reduction failed: nonzero remainder"
    g_nonzero = sum(1 for c in g if c)
    suppU = len(U)
    suppV = [len(q) for q in V]
    D = Delta + poly_deg(U)
    actual_D = max([poly_deg(U) + Delta] +
                   ([poly_deg(q) + B for q in V if q] or [-1]))
    assert actual_D == D
    total_supp = suppU + sum(suppV)
    # Naive assembled NS monomial occurrences: sum of product term counts.
    # This is a certificate-size stand-in, not a minimized PC proof length.
    assembled = suppU * len(F) + sum(
        len(q) * g_nonzero for q in V if q
    )
    return {
        "D": D,
        "degU": poly_deg(U),
        "suppU": suppU,
        "suppV": suppV,
        "total_supp": total_supp,
        "assembled": assembled,
        "F_terms": len(F),
        "g_terms": g_nonzero,
        "macaulay_cols": comb(D + m, m),
    }


def find_finite_field_sos(p):
    """Find c,d with c^2+d^2=-1 mod p; verify scalar 3-square identity."""
    assert p % 2 == 1
    sq = {(y * y) % p: y for y in range(p)}
    found = None
    for x in range(p):
        need = (-1 - x * x) % p
        if need in sq:
            found = (x, sq[need])
            break
    assert found is not None
    c, d = found
    assert (c * c + d * d) % p == p - 1
    inv2 = (p + 1) // 2
    ok = True
    for t in range(p):
        a = ((t + 1) * inv2) % p
        b = ((t - 1) * inv2) % p
        rhs = (a * a + (c * c % p) * (b * b % p)
               + (d * d % p) * (b * b % p)) % p
        if rhs != t % p:
            ok = False
            break
    assert ok
    return c, d, ok


_TERMS_CACHE = {}


def get_terms(m, a, b, p):
    key = (m, a, b, p)
    if key not in _TERMS_CACHE:
        _TERMS_CACHE[key] = ict.build_poly_terms(m, a, b, p)
    return _TERMS_CACHE[key]


def run_case(name, p, a, b, n, m, B, seed):
    t0 = time.perf_counter()
    terms = get_terms(m, a, b, p)
    xs = ict.curve_xs(p, a, b)
    rnd = random.Random(seed)
    S = rnd.sample(sorted(xs.keys()), B)
    # Truth table over all T via exhaustive grid evaluation.
    results = []
    for T in range(p):
        vals, zeros, cond, Delta = ict.eval_grid(terms, m, S, T, p)
        results.append((T, vals, zeros, cond, Delta))
    succ = [r for r in results if r[2] > 0]
    uns = [r for r in results if r[2] == 0]
    assert succ and uns

    # Finite-field SOS collapse identity (same for all targets).
    c, d, sos_ok = find_finite_field_sos(p)

    print(f"[{name}] p={p} n={n} m={m} B={B} grid={B**m} seed={seed} "
          f"reachable_T={len(succ)} unreachable_T={len(uns)} "
          f"targets_checked={p}")
    print(f"  F_p SOS collapse: -1={c}^2+{d}^2 mod {p}; "
          f"scalar 3-square identity all t in F_{p}: {sos_ok}; "
          f"degree-0 constant SOS would 'refute' all {p} targets "
          f"(both reachable and unreachable) -> vacuous/unsound")

    # One reachable representative: actual grid witness, no refutation.
    Tr, vals_r, zr, cond_r, Delta_r = succ[0]
    F_r = poly_from_cond(cond_r, m, p)
    zero_idx = next(i for i, v in enumerate(vals_r) if v == 0)
    node = list(itertools.product(range(B), repeat=m))[zero_idx]
    Snode = tuple(S[j] for j in node)
    print(f"  reachable T={Tr}: grid_zeros={zr}; NS/PC/Macaulay certificate: NONE "
          f"(ideal proper); witness x={Snode} with F_T(x)=0 mod {p}; "
          f"F_T_terms={len(F_r)}; Delta={Delta_r}; "
          f"moment_dim_at_degB=C({B}+{m},{m})={comb(B+m,m)} "
          f"vs grid={B**m}")

    # Two sampled unreachable representatives with full explicit NS stats.
    for T, vals, zeros, cond, Delta in uns[:2]:
        F = poly_from_cond(cond, m, p)
        invvals = [pow(v, p - 2, p) for v in vals]
        flat, supp, maxdeg, W = ict.inverse_stats(invvals, m, S, p)
        # verify inverse at every grid point
        Uvals = ict.eval_coeff_poly(flat, m, S, p)
        assert all(Uvals[i] * vals[i] % p == 1 for i in range(B ** m))
        st = ns_certificate(flat, F, m, B, S, p, Delta)
        assert st["degU"] == maxdeg
        assert st["D"] >= B
        print(f"  unreachable T={T}: grid_zeros=0; degU={st['degU']}; "
              f"Dmin={st['D']} (>=B={B}); supp(U)={st['suppU']}/{B**m}; "
              f"NS_supports: A={st['suppU']}, V_i={st['suppV']}, "
              f"total={st['total_supp']}; assembled_NS_terms={st['assembled']}; "
              f"F_T_terms={st['F_terms']}, g_S_terms={st['g_terms']}; "
              f"dense_Macaulay_cols=C(D+m,m)={st['macaulay_cols']}; "
              f"moment_dim_at_degB={comb(B+m,m)}")

        # Direct normal-form linear consistency check at degU-1 / degU
        # (only for the first unreachable representative of each case).
        if T == uns[0][0]:
            d_ok = maxdeg
            d_bad = d_ok - 1
            ok_d = ict.normal_form_linear_check(
                vals, T, cond, Delta, m, S, p, W, d_ok)
            ok_bad = ict.normal_form_linear_check(
                vals, T, cond, Delta, m, S, p, W, d_bad) if d_bad >= 0 else False
            assert ok_d and not ok_bad
            print(f"    direct linear check T={T}: multiplier degree {d_bad} "
                  f"(cert deg {Delta+d_bad}) inconsistent={not ok_bad}; "
                  f"degree {d_ok} (cert deg {Delta+d_ok}) consistent={ok_d}")

    print(f"  elapsed_s={time.perf_counter()-t0:.2f}")
    return time.perf_counter() - t0


def main():
    start = time.perf_counter()
    print("SOS/PC/Groebner rejection toy (tiny brute-force/stand-in; not m=5/6)")
    print("Curve T101: p=101, a=59, b=6, n=107; S seeded sample of x(E(F_p))")
    print()
    cases = [
        ("T101", 101, 59, 6, 107, 2, 2, 12345),
        ("T101", 101, 59, 6, 107, 2, 3, 111),
        ("T101", 101, 59, 6, 107, 2, 4, 222),
        ("T101", 101, 59, 6, 107, 3, 2, 12345),
        ("T101", 101, 59, 6, 107, 3, 3, 12346),
    ]
    for c in cases:
        run_case(*c)
        print()
    print(f"total_runtime_s={time.perf_counter()-start:.2f}")
    print("Scope: tiny p=101,m=2/3,B<=4 brute-force/stand-in; no DLP, no "
          "m=5/6 run, no asymptotic algorithm claim.")


if __name__ == "__main__":
    main()
