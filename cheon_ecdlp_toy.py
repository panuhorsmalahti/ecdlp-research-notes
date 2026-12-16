#!/usr/bin/env python3
"""
Cheon's auxiliary-input algorithm for ECDLP (the n-1 case), implemented on
toy prime-order elliptic-curve subgroups.

Reference: Jung Hee Cheon, "Discrete Logarithm Problems with Auxiliary
Inputs", EUROCRYPT 2006 / J. Cryptology 2010.

Setting: G = <P> is an elliptic-curve subgroup of prime order n, Q = [alpha]P,
and in addition the auxiliary element H = [alpha^d]P is given, where d is a
positive divisor of n-1.  Cheon's algorithm recovers alpha in
O(sqrt((n-1)/d) + sqrt(d)) exponentiations (scalar multiplications) using
O(max(sqrt((n-1)/d), sqrt(d))) storage.

For d ~ n^(1/3), sqrt((n-1)/d) ~ n^(1/3), so this is an O(n^(1/3))
exponentiation-count algorithm -- but ONLY when H is supplied.  Without the
auxiliary point H, standard ECDLP has no such input and this is not an
attack on ECDSA/ECDH.

Curves used for the experiment are deliberately chosen so that n-1 has a
known divisor d near n^(1/3): n = d*q + 1 with d=2*d1, d1,q prime, n prime,
and E: y^2 = x^3 - x over F_p with p = 4n - 1 (hence #E(F_p) = 4n and a
prime-order subgroup of order n).
"""

from __future__ import annotations

import math
import random
import sys
import time

from cuberoot_dlog import EllipticCurve, is_prime, next_prime


def ceil_sqrt(n: int) -> int:
    r = math.isqrt(n)
    return r if r * r == n else r + 1


def find_curve_with_known_factor(bits: int, d_bits: int, seed: int = 1234):
    """
    Find prime n with a known divisor d of n-1 of about d_bits bits, and
    p = 4n - 1 prime.  n-1 = d*q with d = 2*d1, d1 and q prime.
    Returns (n, p, d, q, d1).
    """
    rng = random.Random(seed)
    q_bits = bits - d_bits
    lo_d = 1 << (d_bits - 2)      # d1 has d_bits-1 bits; d=2*d1 has d_bits
    hi_d = 1 << (d_bits - 1)
    lo_q = 1 << (q_bits - 1)
    hi_q = 1 << q_bits
    tries = 0
    while True:
        tries += 1
        d1 = next_prime(rng.randrange(lo_d, hi_d))
        if d1 >= hi_d:
            continue
        d = 2 * d1
        q = next_prime(rng.randrange(lo_q, hi_q))
        if q >= hi_q:
            continue
        n = d * q + 1
        if n.bit_length() != bits + 1 and n >= (1 << bits):
            # bits is approximate; accept n below 2^bits for clean scaling
            continue
        if n > (1 << bits):
            continue
        if not is_prime(n):
            continue
        p = 4 * n - 1
        if is_prime(p):
            return n, p, d, q, d1


def primitive_root_mod_prime(n: int, prime_factors):
    """Find a generator of F_n^* for prime n, given distinct prime factors of n-1."""
    phi = n - 1
    for g in range(2, n):
        if all(pow(g, phi // r, n) != 1 for r in prime_factors):
            return g
    raise RuntimeError("no primitive root found")


def cheon_n_minus_1(curve: EllipticCurve, P, Q, H, alpha, d: int, q: int, d1: int):
    """
    Solve Q = [alpha]P given H = [alpha^d]P, for d | n-1.
    Returns dict of statistics and recovered alpha.
    """
    n = curve.ell
    assert (n - 1) % d == 0
    M = (n - 1) // d  # = q
    zeta = primitive_root_mod_prime(n, [2, d1, q])
    smul = curve.scalar_mul
    add = curve.add
    exp_count = 0
    add_count = 0

    def exp_point(k, A):
        nonlocal exp_count, add_count
        exp_count += 1
        # scalar_mul cost in point additions ~ 1.5*bitlength
        add_count += 2 * k.bit_length()
        return smul(k, A)

    # ---------------- Stage 1: recover k0 = k mod M where alpha = zeta^k ----
    # H = [zeta^{d k} mod n]P = [c^k mod n]P with c = zeta^d mod n of order M.
    c = pow(zeta, d, n)
    m1 = ceil_sqrt(M)
    # baby table B_u = [c^u]P, u=0..m1-1
    baby = {}
    cur = P  # B_0 = [c^0]P = P
    baby[cur] = 0
    for u in range(1, m1):
        cur = exp_point(c, cur)
        baby[cur] = u
    # giant steps G_v = [c^{-m1 v}]H, v=0..ceil(M/m1)
    c_inv_m = pow(pow(c, -1, n), m1, n)
    giant = H
    w = None
    v = 0
    while v <= M // m1 + 1:
        if giant in baby:
            u = baby[giant]
            cand = u + m1 * v
            if cand < M:
                w = cand
                break
        giant = exp_point(c_inv_m, giant)
        v += 1
    if w is None:
        raise RuntimeError("Cheon stage 1 failed (BSGS table limit)")
    k0 = w  # k mod M

    # ---------------- Stage 2: recover k1 in [0,d-1] ----------------------
    # alpha = zeta^{k0} * eta^{k1}, eta = zeta^M mod n has order d.
    eta = pow(zeta, M, n)
    a0 = pow(zeta, k0, n)
    # T = [eta^{k1}]P = [a0^{-1}](Q - [a0]P) + P
    diff = add(Q, smul(n - a0 if a0 else 0, P))  # Q - [a0]P
    inv_a0 = pow(a0, -1, n)
    T = add(exp_point(inv_a0, diff), P)
    m2 = ceil_sqrt(d)
    baby2 = {}
    cur = P  # eta^0 * P = P
    baby2[cur] = 0
    for u in range(1, m2):
        cur = exp_point(eta, cur)
        baby2[cur] = u
    eta_inv_m = pow(pow(eta, -1, n), m2, n)
    giant = T
    k1 = None
    v = 0
    while v <= d // m2 + 1:
        if giant in baby2:
            u = baby2[giant]
            cand = u + m2 * v
            if cand < d:
                k1 = cand
                break
        giant = exp_point(eta_inv_m, giant)
        v += 1
    if k1 is None:
        raise RuntimeError("Cheon stage 2 failed (BSGS table limit)")

    k = (k0 + M * k1) % (n - 1)
    alpha_rec = pow(zeta, k, n)
    ok = (alpha_rec == alpha) and (smul(alpha_rec, P) == Q)
    return {
        "alpha": alpha_rec, "ok": ok, "d": d, "M": M,
        "m1": m1, "m2": m2, "exp_count": exp_count,
        "approx_adds": add_count,
        "table_entries": (m1 - 1, m2 - 1),
    }


def run_experiment(bits_list=(18, 24, 30, 36)):
    print("Cheon's auxiliary-input ECDLP algorithm (n-1 case) on toy elliptic curves")
    print("Auxiliary input H = [alpha^d]P with d | n-1, d ~= n^(1/3)")
    print()
    rows = []
    for bits in bits_list:
        d_bits = max(4, round(bits / 3.0))
        n, p, d, q, d1 = find_curve_with_known_factor(bits, d_bits, seed=100 + bits)
        curve = EllipticCurve(n, p)
        P = curve.G
        rng = random.Random(200 + bits)
        trials = 5
        stats = []
        t0 = time.time()
        for _ in range(trials):
            alpha = rng.randrange(1, n)
            Q = curve.scalar_mul(alpha, P)
            H = curve.scalar_mul(pow(alpha, d, n), P)
            res = cheon_n_minus_1(curve, P, Q, H, alpha, d, q, d1)
            assert res["ok"], "Cheon recovery failed"
            stats.append(res)
        elapsed = time.time() - t0
        avg_exp = sum(s["exp_count"] for s in stats) / len(stats)
        avg_adds = sum(s["approx_adds"] for s in stats) / len(stats)
        n13 = n ** (1.0 / 3.0)
        rows.append({
            "bits": bits, "n": n, "p": p, "d": d, "M": q,
            "m1": stats[0]["m1"], "m2": stats[0]["m2"],
            "exp_count": avg_exp, "approx_adds": avg_adds,
            "time": elapsed / trials,
        })
        print(f"bits={bits:2d} n={n} d={d} M={q} m1={stats[0]['m1']} "
              f"m2={stats[0]['m2']} exp/scalar-mults={avg_exp:.1f} "
              f"[{avg_exp / n13:.2f} n^(1/3)] "
              f"adds~{avg_adds:.0f} time={elapsed/trials:.3f}s solved={trials}/{trials}")

    print()
    print("Scaling summary:")
    print(f"{'bits':>4} {'n':>14} {'d':>8} {'m1':>6} {'m2':>5} "
          f"{'scalar mults':>12} {'mults/n^(1/3)':>14}")
    for r in rows:
        n13 = r["n"] ** (1.0 / 3.0)
        print(f"{r['bits']:>4} {r['n']:>14} {r['d']:>8} {r['m1']:>6} "
              f"{r['m2']:>5} {r['exp_count']:>12.1f} "
              f"{r['exp_count'] / n13:>14.3f}")
    if len(rows) >= 2:
        xs = [math.log(r["n"]) for r in rows]
        ys = [math.log(r["exp_count"]) for r in rows]
        mx = sum(xs) / len(xs); my = sum(ys) / len(ys)
        slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
        print()
        print(f"Log-log slope of scalar multiplications vs n : {slope:.3f} "
              f"(Cheon d~n^(1/3): ~1/3 = 0.333)")
    print()
    print("Important: H=[alpha^d]P is an EXTRA auxiliary input generated here from")
    print("the secret alpha.  Standard ECDSA/ECDH public data contain only P and Q;")
    print("without H this algorithm does not apply.  Cheon is therefore NOT a")
    print("practical break of standard ECDLP, though it is a genuine non-Bernstein")
    print("O(n^(1/3))-exponentiation algorithm in the auxiliary-input model.")


if __name__ == "__main__":
    bits = [int(a) for a in sys.argv[1:]] or [18, 24, 30, 36]
    run_experiment(bits)
