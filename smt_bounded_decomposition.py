#!/usr/bin/env python3
"""
Experiment: can a general-purpose bit-vector SMT solver act as a practical
bounded Semaev point-decomposition oracle on standard-curve toy instances?

Curve family: secp256k1-like E: y^2 = x^3 + 7 over F_p (small primes p with
prime group order n = #E(F_p)).
Factor base F = all affine curve points whose x-coordinate lies in a short
interval [0, X), so |F| ~ X ~= n^(1/3).  Given target R in E(F_p), the oracle
asks for P1,P2,P3 in F with P1+P2+P3 = R.  This is encoded as bit-vector
constraints over F_p with two affine point-addition formulas (modular
multiplication/remainder), solved by Z3.

This is a candidate implementation of the missing bounded-decomposition
oracle.  It is expected to be exponential and is measured to show whether it
could be practical; it is NOT an O(n^(1/3)) algorithm by itself.
"""

from __future__ import annotations

import math
import random
import statistics
import sys
import time

import sympy as sp
import z3


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def count_points_curve(p, b=7):
    """Exact #E(F_p) for y^2 = x^3 + 7 by direct Legendre sum."""
    total = 1  # point at infinity
    for x in range(p):
        rhs = (x * x * x + b) % p
        leg = legendre(rhs, p)
        if leg == 0:
            total += 1
        elif leg == 1:
            total += 2
    return total


def find_prime_order_curve(bits, seed=1):
    """Find prime p near 2^bits and prime n=#E(F_p) for y^2=x^3+7."""
    rng = random.Random(seed)
    lo = 1 << (bits - 1)
    hi = 1 << bits
    p = lo | 1
    # deterministic-ish search over primes in range
    while p < hi:
        if p not in (2, 3, 7) and sp.isprime(p):
            n = count_points_curve(p)
            if sp.isprime(n):
                return p, n
        p += 2
    raise RuntimeError("no prime-order curve found")


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    r = sp.sqrt_mod(a, p, all_roots=False)
    return int(r) if r is not None else None


def point_add(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1) * pow((2 * y1) % p, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def scalar_mul(k, P, p, n):
    k %= n
    R = None
    A = P
    while k:
        if k & 1:
            R = point_add(R, A, p)
        A = point_add(A, A, p)
        k >>= 1
    return R


def find_generator(p, n, b=7):
    for x in range(1, p):
        rhs = (x * x * x + b) % p
        y = sqrt_mod(rhs, p)
        if y is not None and y != 0:
            return (x, y)
    raise RuntimeError("no generator")


def build_factor_base(p, x_bound, b=7):
    F = []
    for x in range(x_bound):
        rhs = (x * x * x + b) % p
        y = sqrt_mod(rhs, p)
        if y is not None and y != 0:
            F.append((x, y))
            F.append((x, (p - y) % p))
    return F


def smt_decompose(p, R, F, timeout_ms=5000):
    """
    Z3 bit-vector oracle: find P1,P2,P3 in F with P1+P2+P3=R.
    Returns (status, model_points, solve_seconds, stats).
    """
    W = p.bit_length() + 1
    W2 = 2 * W
    pv = z3.BitVecVal(p, W2)

    def ext(a):
        return z3.ZeroExt(W, a)

    def norm(a2):
        # a2 is 2W-bit; reduce mod p and return W-bit
        return z3.Extract(W - 1, 0, z3.URem(a2, pv))

    def mmul(a, b):
        return norm(z3.ZeroExt(W, a) * z3.ZeroExt(W, b))

    def madd(a, b):
        return norm(z3.ZeroExt(W, a) + z3.ZeroExt(W, b))

    def msub(a, b):
        # a - b mod p: compute a + p - b in W+1 bits enough
        return norm(z3.ZeroExt(W, a) + pv - z3.ZeroExt(W, b))

    xs = [z3.BitVec(f"x{i}", W) for i in range(3)]
    ys = [z3.BitVec(f"y{i}", W) for i in range(3)]
    lam1 = z3.BitVec("lam1", W)
    lam2 = z3.BitVec("lam2", W)
    x12 = z3.BitVec("x12", W)
    y12 = z3.BitVec("y12", W)
    s = z3.Solver()
    s.set("timeout", timeout_ms)
    for i in range(3):
        terms = []
        for (fx, fy) in F:
            terms.append(z3.And(xs[i] == fx, ys[i] == fy))
        s.add(z3.Or(*terms))
    # lambda1*(x2-x1) = y2-y1
    s.add(mmul(lam1, msub(xs[1], xs[0])) == msub(ys[1], ys[0]))
    # x12 = lam1^2 - x1 - x2
    s.add(x12 == msub(msub(mmul(lam1, lam1), xs[0]), xs[1]))
    # y12 = lam1*(x1-x12)-y1
    s.add(y12 == msub(mmul(lam1, msub(xs[0], x12)), ys[0]))
    # lambda2*(x3-x12) = y3-y12
    s.add(mmul(lam2, msub(xs[2], x12)) == msub(ys[2], y12))
    # xR = lam2^2 - x12 - x3
    s.add(z3.BitVecVal(R[0], W) == msub(msub(mmul(lam2, lam2), x12), xs[2]))
    # yR = lam2*(x12-xR)-y12
    s.add(z3.BitVecVal(R[1], W) == msub(mmul(lam2, msub(x12, z3.BitVecVal(R[0], W))), y12))
    t0 = time.time()
    res = s.check()
    dt = time.time() - t0
    stats = {"vars": 9, "clauses_approx": len(F) * 3, "timeout": False}
    if res == z3.sat:
        m = s.model()
        pts = [((m.eval(xs[i]).as_long()) % p, (m.eval(ys[i]).as_long()) % p) for i in range(3)]
        return "sat", pts, dt, stats
    if res == z3.unknown:
        stats["timeout"] = True
        return "unknown/timeout", None, dt, stats
    return "unsat", None, dt, stats


def main():
    bits_list = [int(a) for a in sys.argv[1:]] or [8, 10, 12, 14]
    print("SMT bounded Semaev 3-sum decomposition on secp256k1-like toy curves")
    print("E: y^2 = x^3 + 7 mod p, prime order n, factor base x in [0, X), X ~= n^(1/3)")
    print("Oracle: Z3 bit-vector point-addition constraints; timeout 5s per query")
    print()
    rows = []
    for bits in bits_list:
        p, n = find_prime_order_curve(bits, seed=42 + bits)
        G = find_generator(p, n)
        B_target = max(4, int(round(n ** (1.0 / 3.0))))
        # choose x_bound so |F| ~ B_target (each x gives 0 or 2 points)
        x_bound = max(2, B_target // 2 + 1)
        F = build_factor_base(p, x_bound)
        # ensure enough F, expand x_bound if needed
        while len(F) < B_target:
            x_bound += 1
            F = build_factor_base(p, x_bound)
        rng = random.Random(1000 + bits)
        times = []
        statuses = []
        q = 3
        for _ in range(q):
            # make a guaranteed decomposable target from three random factor-base points
            a, b_, c = (rng.choice(F) for _ in range(3))
            R = point_add(point_add(a, b_, p), c, p)
            status, pts, dt, stats = smt_decompose(p, R, F, timeout_ms=5000)
            statuses.append(status)
            times.append(dt)
            if status == "sat":
                assert point_add(point_add(pts[0], pts[1], p), pts[2], p) == R
        avg_t = sum(times) / len(times)
        rows.append((bits, p, n, B_target, len(F), x_bound, statuses, avg_t))
        print(f"bits={bits:2d} p={p} n={n} |F|={len(F)} X={x_bound} "
              f"statuses={statuses} avg_time={avg_t:.3f}s")
    print()
    print("Summary")
    print(f"{'bits':>4} {'p':>7} {'n':>7} {'|F|':>5} {'sat':>4} {'timeout':>8} {'avg_time':>9}")
    for bits, p, n, Bt, B, X, st, avg_t in rows:
        nsat = st.count("sat")
        nto = sum(1 for x in st if "unknown" in x)
        print(f"{bits:>4} {p:>7} {n:>7} {B:>5} {nsat:>4} {nto:>8} {avg_t:>9.3f}")
    print()
    print("Interpretation: if solve time grows exponentially with bit length (and")
    print("timeouts appear quickly), bit-vector SMT is not a polynomial-time bounded")
    print("decomposition oracle.  It only demonstrates the missing-oracle interface on")
    print("tiny standard-curve instances; it does not yield a practical ECDLP attack.")


if __name__ == "__main__":
    main()
