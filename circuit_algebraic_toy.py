#!/usr/bin/env python3
"""
Small exact toy for the circuit/algebraic-cryptanalysis option.

It does NOT implement an ECDLP attack beyond toy size.  It measures, on
prime-order subgroups of tiny Montgomery curves over F_p (p = 2^B - c with
small c, n ~ 2^b, b = 6..11):

  1. algebraic degree of x([k]G), y([k]G) as functions of the b bits of k
     (multilinear degree over F_p, and ANF degree of each coordinate bit);
  2. algebraic immunity (AI) of each coordinate bit (b <= 10);
  3. a finite-field-arithmetic bit-vector circuit for the x-only Montgomery
     ladder, solved by Z3's QF_BV bit-blaster/SAT solver with a short timeout;
  4. an exhaustive scalar scan as an honest toy baseline only.

The circuit model uses 10 field multiplications per scalar bit:
xDBL = 5 mults (including a24*C), xADD = 5 mults (ZD=1 saves one mult, XD=xG
is one constant mult).  "core_ANDs" below is only the schoolbook B^2 partial
product count per field multiplication, not the full gate count (adders,
reduction and XOR gates are omitted).

Everything here is exact for the stated tiny instances.  No extrapolation to
cryptographic sizes is claimed as an attack.
"""
from __future__ import annotations

import time
import z3

# (p, A, n): E_A: y^2 = x^3 + A*x^2 + x (mod p), #E_A(F_p) = 4*n, n prime.
# p = 2^B - c with c = 1, 3, 3, 3, 9, 3.
FIXTURES = [
    (127, 10, 37),
    (251, 38, 67),
    (509, 20, 131),
    (1021, 4, 269),
    (2039, 74, 523),
    (4093, 4, 1031),
]
AI_MAX_B = 10
SAT_SIZES = (6, 7, 8)
SAT_TIMEOUT_MS = 1200


# ---------------------------------------------------------------------------
# Tiny Montgomery curve arithmetic (affine, exhaustive when needed)
# ---------------------------------------------------------------------------
def is_square(a: int, p: int) -> bool:
    a %= p
    return a == 0 or pow(a, (p - 1) // 2, p) == 1


def sqrt_mod(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    for r in range(1, p):
        if r * r % p == a:
            return r
    raise ValueError("not a square")


def mont_add(P, Q, p: int, A: int):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + 2 * A * x1 + 1) % p
        lam = lam * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) % p * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - A - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return x3, y3


def mont_mul(k: int, P, p: int, A: int):
    R = None
    Q = P
    while k:
        if k & 1:
            R = mont_add(R, Q, p, A)
        Q = mont_add(Q, Q, p, A)
        k >>= 1
    return R


def find_generator(p: int, A: int, n: int):
    """Deterministically find a point of exact prime order n (cofactor 4)."""
    for x in range(p):
        rhs = (x * x * x + A * x * x + x) % p
        if rhs == 0 or not is_square(rhs, p):
            continue
        y = sqrt_mod(rhs, p)
        for yy in (y, (-y) % p):
            Q = mont_mul(4, (x, yy), p, A)
            if Q is None or Q[1] == 0:
                continue
            if mont_mul(n, Q, p, A) is None:
                return Q
    raise RuntimeError("no prime-order generator found")


# ---------------------------------------------------------------------------
# ANF degree and algebraic immunity
# ---------------------------------------------------------------------------
def mobius_degree(vals, b: int, mod: int):
    """Multilinear degree over Z/mod (prime) and number of nonzero coefficients."""
    arr = [v % mod for v in vals]
    M = 1 << b
    for i in range(b):
        step = 1 << i
        for mask in range(M):
            if mask & step:
                arr[mask] = (arr[mask] - arr[mask ^ step]) % mod
    deg = 0
    nz = 0
    for mask, coef in enumerate(arr):
        if coef:
            nz += 1
            deg = max(deg, mask.bit_count())
    return deg, nz


def has_annihilator(tt, b: int, d: int) -> bool:
    """Is there a nonzero degree <= d Boolean g vanishing on support(tt)?"""
    cols = [m for m in range(1 << b) if m.bit_count() <= d]
    col_index = {m: j for j, m in enumerate(cols)}
    basis = {}
    for x, val in enumerate(tt):
        if not val:
            continue
        row = 0
        sub = x
        while True:
            j = col_index.get(sub)
            if j is not None:
                row |= 1 << j
            if sub == 0:
                break
            sub = (sub - 1) & x
        r = row
        while r:
            pv = r.bit_length() - 1
            if pv in basis:
                r ^= basis[pv]
            else:
                basis[pv] = r
                break
        if len(basis) == len(cols):
            return False
    return True


def algebraic_immunity(tt, b: int) -> int:
    comp = [1 - v for v in tt]
    for d in range(0, (b + 1) // 2 + 2):
        if has_annihilator(tt, b, d) or has_annihilator(comp, b, d):
            return d
    raise RuntimeError("AI search bound unexpectedly too small")


# ---------------------------------------------------------------------------
# Z3 QF_BV circuit for x-only Montgomery ladder
# ---------------------------------------------------------------------------
def build_sat_instance(p: int, A: int, n: int, xG: int, target_x: int,
                       b: int, timeout_ms: int):
    B = p.bit_length()
    c = (1 << B) - p
    W = B + 4  # enough for c <= 9 and B >= 7

    def bv(v, w=W):
        return z3.BitVecVal(v, w)

    def fold(t):
        # t is W bits; replace 2^B by c and add low B bits
        low = z3.ZeroExt(4, z3.Extract(B - 1, 0, t))
        high = z3.ZeroExt(B, z3.Extract(W - 1, B, t))
        return low + bv(c) * high

    def red(z):
        # z has width 2B and represents a product of two canonical B-bit values
        t = fold(z3.ZeroExt(4, z3.Extract(B - 1, 0, z))
                 + bv(c) * z3.ZeroExt(4, z3.Extract(2 * B - 1, B, z)))
        t = fold(t)
        t = fold(t)
        t = fold(t)
        return z3.Extract(B - 1, 0, z3.If(z3.UGE(t, bv(p)), t - bv(p), t))

    def fmul(a, b_):
        return red(z3.ZeroExt(B, a) * z3.ZeroExt(B, b_))

    def fconst(a, cc):
        return z3.Extract(B - 1, 0,
                          red(z3.ZeroExt(B, a) * z3.BitVecVal(cc, 2 * B)))

    def fadd(a, b_):
        t = z3.ZeroExt(1, a) + z3.ZeroExt(1, b_)
        return z3.Extract(B - 1, 0,
                          z3.If(z3.UGE(t, z3.BitVecVal(p, B + 1)),
                                t - z3.BitVecVal(p, B + 1), t))

    def fsub(a, b_):
        t = z3.ZeroExt(1, a) + z3.BitVecVal(p, B + 1) - z3.ZeroExt(1, b_)
        return z3.Extract(B - 1, 0,
                          z3.If(z3.UGE(t, z3.BitVecVal(p, B + 1)),
                                t - z3.BitVecVal(p, B + 1), t))

    a24 = (A + 2) * pow(4, -1, p) % p

    def xdbl(P):
        X, Z = P
        Ap = fadd(X, Z)
        Am = fsub(X, Z)
        AA = fmul(Ap, Ap)
        BB = fmul(Am, Am)
        C = fsub(AA, BB)
        return fmul(AA, BB), fmul(C, fadd(BB, fconst(C, a24)))

    XDc = z3.BitVecVal(xG, B)
    ZDc = z3.BitVecVal(1, B)

    def xadd(P, Q):
        XP, ZP = P
        XQ, ZQ = Q
        DA = fsub(XP, ZP)
        CB = fadd(XQ, ZQ)
        T1 = fmul(DA, CB)
        CB = fsub(XQ, ZQ)
        AA = fadd(XP, ZP)
        T2 = fmul(CB, AA)
        S = fadd(T1, T2)
        D = fsub(T1, T2)
        return fmul(ZDc, fmul(S, S)), fmul(XDc, fmul(D, D))

    k = z3.BitVec("k", b)
    R0 = (z3.BitVecVal(1, B), z3.BitVecVal(0, B))       # point at infinity
    R1 = (z3.BitVecVal(xG, B), z3.BitVecVal(1, B))      # G
    for i in range(b - 1, -1, -1):
        bit = z3.Extract(i, i, k)
        # conditional swap before the ladder step
        S0 = tuple(z3.If(bit == 1, v, u) for u, v in zip(R0, R1))
        S1 = tuple(z3.If(bit == 1, u, v) for u, v in zip(R0, R1))
        newR1 = xadd(S0, S1)
        newR0 = xdbl(S0)
        # conditional swap back
        R0 = tuple(z3.If(bit == 1, v, u) for u, v in zip(newR0, newR1))
        R1 = tuple(z3.If(bit == 1, u, v) for u, v in zip(newR0, newR1))

    s = z3.Solver()
    s.set("timeout", timeout_ms)
    s.set("random_seed", 0)
    # x(R0) = target_x  <=>  X0 = target_x * Z0 (mod p)
    s.add(R0[0] == fconst(R0[1], target_x))
    return s, k


def stat_contains(stats, needle):
    for key, val in stats:
        if needle in key:
            return val
    return None


# ---------------------------------------------------------------------------
# Table builders
# ---------------------------------------------------------------------------
def anf_ai_tables():
    print("== ANF degree / algebraic immunity (exact truth tables) ==")
    print("p      A     n     b   B   #E=4n  Fp_deg(x,y)  "
          "F2_bit_deg(min/mean/max)  AI(min/mean/max)")
    for (p, A, n) in FIXTURES:
        G = find_generator(p, A, n)
        assert mont_add(G, G, p, A) is not None
        B = p.bit_length()
        b = n.bit_length()
        M = 1 << b
        xs = []
        ys = []
        for k in range(M):
            Q = mont_mul(k, G, p, A)
            xs.append(0 if Q is None else Q[0])
            ys.append(0 if Q is None else Q[1])
        dx, _ = mobius_degree(xs, b, p)
        dy, _ = mobius_degree(ys, b, p)
        bit_degs = []
        ais = []
        for vals in (xs, ys):
            for j in range(B):
                tt = [(v >> j) & 1 for v in vals]
                dg, _ = mobius_degree(tt, b, 2)
                bit_degs.append(dg)
                if b <= AI_MAX_B:
                    ais.append(algebraic_immunity(tt, b))
        ai_txt = (f"{min(ais)}/{sum(ais)/len(ais):.2f}/{max(ais)}"
                  if ais else "-")
        print(f"{p:<6} {A:<5} {n:<5} {b:<3} {B:<3} {4*n:<6} "
              f"({dx},{dy})        "
              f"{min(bit_degs)}/{sum(bit_degs)/len(bit_degs):.2f}/{max(bit_degs)}"
              f"           {ai_txt}")


def sat_table():
    print()
    print(f"== Z3 QF_BV bit-vector circuit (timeout {SAT_TIMEOUT_MS} ms/target) ==")
    print("b  p     n    target_x  field_mults  core_ANDs  result   "
          "build_s  solve_s  conflicts  decisions  k_returned  verified")
    brute = {}
    sat_timeout_counts = {}
    for (p, A, n) in FIXTURES:
        G = find_generator(p, A, n)
        b = n.bit_length()
        if b not in SAT_SIZES:
            continue
        B = p.bit_length()
        field_mults = 10 * b + 1
        core_ands = field_mults * B * B
        targets = [1, n // 2, n - 2]
        bf_total_adds = 0
        bf_total_wall = 0.0
        n_timeouts = 0
        for x in targets:
            Q = mont_mul(x, G, p, A)
            target_x = Q[0]

            # Honest exhaustive toy scan (used only as a baseline)
            t_bf = time.perf_counter()
            R = None
            found = None
            adds = 0
            for kk in range(n):
                if R is not None and R[0] == target_x:
                    found = kk
                    break
                R = mont_add(R, G, p, A)
                adds += 1
            bf_wall = time.perf_counter() - t_bf
            assert found is not None
            bf_total_adds += adds
            bf_total_wall += bf_wall

            t0 = time.perf_counter()
            s, kvar = build_sat_instance(p, A, n, G[0], target_x, b,
                                         SAT_TIMEOUT_MS)
            build_s = time.perf_counter() - t0
            t1 = time.perf_counter()
            res = s.check()
            solve_s = time.perf_counter() - t1
            st = s.statistics()
            conflicts = stat_contains(st, "conflicts")
            decisions = stat_contains(st, "decisions")
            if res == z3.sat:
                kret = s.model()[kvar].as_long()
                Qk = mont_mul(kret, G, p, A)
                ok = Qk is not None and Qk[0] == target_x
                ktxt = str(kret)
                out = "sat"
            else:
                ktxt = "-"
                ok = False
                out = "unknown" if res == z3.unknown else str(res)
                if res == z3.unknown:
                    n_timeouts += 1
            print(f"{b:<2} {p:<5} {n:<4} {target_x:<9} {field_mults:<12} "
                  f"{core_ands:<10} {out:<8} {build_s:<8.3f} {solve_s:<8.3f} "
                  f"{str(conflicts):<10} {str(decisions):<10} {ktxt:<11} {ok}")
        brute[b] = (n, bf_total_adds / len(targets), bf_total_wall / len(targets))
        sat_timeout_counts[b] = n_timeouts
    print()
    print("== Exact exhaustive scalar-scan baseline (toy sizes only) ==")
    print("b  n    avg_group_adds  avg_wall_s  SAT_timeouts(out of 3)")
    for b in sorted(brute):
        n, avg_adds, avg_wall = brute[b]
        print(f"{b:<2} {n:<4} {avg_adds:<15.2f} {avg_wall:<11.6f} "
              f"{sat_timeout_counts[b]}")


def main():
    print("Circuit/algebraic toy: prime-order Montgomery subgroups over tiny prime fields")
    print("E_A: y^2 = x^3 + A*x^2 + x (mod p), p=2^B-c, #E_A=4n (n prime)")
    print(f"Z3 version: {z3.get_version_string()}")
    print()
    # Sanity line for fixtures/generators
    print("Fixtures (p, A, n, b, B, G):")
    for (p, A, n) in FIXTURES:
        G = find_generator(p, A, n)
        assert (G[1] * G[1] - (G[0] ** 3 + A * G[0] ** 2 + G[0])) % p == 0
        assert mont_mul(n, G, p, A) is None
        print(f"  p={p:<5} A={A:<3} n={n:<5} b={n.bit_length():<2} "
              f"B={p.bit_length():<2} G={G}")
    print()
    anf_ai_tables()
    sat_table()


if __name__ == "__main__":
    main()
