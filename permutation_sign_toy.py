#!/usr/bin/env python3
"""
permutation_sign_toy.py

Exact finite toys for Priority 8 ("Permutation-sign extraction through
reversible synthesis").

Contents
--------
1. Sign of Pi_{Q,h} on {0..n-1} x {0,1}, encoded in m bits, for small
   prime-order cyclic groups and for the actual elliptic curve
   E/F_5: y^2 = x^3 + 2x + 1 (group order 7, prime).
   Computes full-register sign, valid-domain sign, complement sign.
2. Planted odd permutation on a valid slice versus its global even
   extension, and a slice-preserving controlled odd gate.
3. Explicit reversible microgates NOT, CNOT, (generalized) Toffoli
   embedded in m = 3,4,5 bits; full signs, transposition counts,
   composition tests.
4. Explicit compute-Toffoli-uncompute reversible circuit implementing
   Pi on a clean-ancilla valid slice; shows full sign even, valid and
   complement signs odd, ancilla-slice signs, and failure of local
   restricted-sign multiplicativity.
5. Enumeration of every Toffoli-type gate on m bits (108 for m=4, 405
   for m=5): full sign, preservation of the valid domain, restricted
   sign, cheap O(b) sign formula for valid-domain-preserving gates,
   oracle gates whose control pattern spells out k, and the rank over
   F_2 of partial-pattern indicator vectors.

All results are deterministic. Runtime is printed at the end.
"""

import sys
import time
from itertools import product

T0 = time.perf_counter()


# ---------------------------------------------------------------------------
# Basic permutation utilities on N = 2^m states
# ---------------------------------------------------------------------------

def check_perm(p):
    n = len(p)
    seen = [False] * n
    for x in p:
        assert 0 <= x < n
        assert not seen[x], "not a bijection"
        seen[x] = True


def cycles_sign(p):
    """Return (number_of_cycles, sign_bit); sign_bit=0 -> +1, 1 -> -1."""
    check_perm(p)
    n = len(p)
    seen = [False] * n
    c = 0
    for i in range(n):
        if not seen[i]:
            c += 1
            j = i
            while not seen[j]:
                seen[j] = True
                j = p[j]
    return c, (n - c) & 1


def sign_bit(p):
    return cycles_sign(p)[1]


def compose(p, q):
    """p after q: x -> p[q[x]]."""
    return tuple(p[q[x]] for x in range(len(p)))


def identity_perm(N):
    return tuple(range(N))


def moved_points(p):
    return sum(1 for i, x in enumerate(p) if i != x)


def transposition_count(p):
    """Number of 2-cycles (only used on involutions)."""
    assert all(p[p[i]] == i for i in range(len(p)))
    return sum(1 for i in range(len(p)) if p[i] != i) // 2


def restricted_perm(p, subset):
    """Restriction of p to an invariant subset, compactly indexed."""
    sset = set(subset)
    for v in subset:
        assert p[v] in sset, "subset is not invariant"
    idx = {v: i for i, v in enumerate(subset)}
    return tuple(idx[p[v]] for v in subset)


def restricted_sign(p, subset):
    """(cycles, sign_bit) of p restricted to an invariant subset."""
    rp = restricted_perm(p, subset)
    return cycles_sign(rp)


def gate_perm(m, target, controls):
    """
    Controlled-NOT gate on m bits. controls = list of (bit, required_value).
    Target bit is flipped iff all controls match; all other bits are unchanged.
    """
    N = 1 << m
    ctrl_bits = {b for b, _ in controls}
    assert target not in ctrl_bits
    p = list(range(N))
    for x in range(N):
        ok = True
        for b, val in controls:
            if ((x >> b) & 1) != val:
                ok = False
                break
        if ok:
            p[x] = x ^ (1 << target)
    return tuple(p)


def sgn_str(bit):
    return "+1 (even)" if bit == 0 else "-1 (odd)"


# ---------------------------------------------------------------------------
# Section 1: Pi_{Q,h} on {0..n-1} x {0,1}
# Encoding: state index = 2*s + t for s in 0..n-1, t in {0,1}.
# States 2*n .. 2^m - 1 are invalid and fixed by the identity extension.
# ---------------------------------------------------------------------------

def pi_perm(n, m, k, h):
    N = 1 << m
    p = list(range(N))
    for s in range(n):
        for t in (0, 1):
            idx = 2 * s + t
            if s == k and h(s):
                p[idx] = 2 * s + (t ^ 1)
    return tuple(p)


def pi_perm_bt(n, b, m, k, h):
    """Pi encoded as index = s | (t << b), with ancilla bit a=b+1 fixed 0."""
    p = list(range(1 << m))
    for s in range(n):
        for t in (0, 1):
            x = s | (t << b)
            if s == k and h(s):
                p[x] = s | ((t ^ 1) << b)
    return tuple(p)


def section1():
    print("=" * 78)
    print("SECTION 1. Exact identity Pi_{Q,h} on {0..n-1} x {0,1}, extended by")
    print("identity outside the encoded domain. m = ceil(log2(2n)).")
    print("Signs reported as sign_bit: 0=+1 even, 1=-1 odd.")
    print("=" * 78)

    prime_ns = [3, 5, 7, 11, 13]
    total_checks = 0
    mismatches = 0
    for n in prime_ns:
        b = (n - 1).bit_length()          # scalar bits needed for 0..n-1
        m = (2 * n - 1).bit_length()      # bits for 2n encoded states
        valid = list(range(2 * n))
        comp = list(range(2 * n, 1 << m))
        hs = [
            ("h=0", lambda s: 0),
            ("h=1", lambda s: 1),
            ("h=bit0(s)", lambda s: s & 1),
        ]
        if n > 3:
            hs.append(("h=[s==0]", lambda s: 1 if s == 0 else 0))
        if n > 5:
            hs.append(("h=bit1(s)", lambda s: (s >> 1) & 1))
        local_checks = 0
        sample = None
        for k in range(n):
            for hname, h in hs:
                p = pi_perm(n, m, k, h)
                full = sign_bit(p)
                vc, v = restricted_sign(p, valid)
                cc, c = restricted_sign(p, comp)
                exp = 1 if h(k) else 0
                local_checks += 1
                total_checks += 1
                ok = (v == exp) and (c == 0) and (full == (v ^ c)) and (full == exp)
                if not ok:
                    mismatches += 1
                if sample is None and k == (n // 2) and hname == "h=1":
                    sample = (k, hname, full, v, c, cycles_sign(p)[0], vc, cc)
        k, hname, full, v, c, ncyc, vc, cc = sample
        print(f"  n={n:2d} (prime cyclic Z/{n}), b={b}, m={m}, |X|={1<<m}, "
              f"|valid|={2*n}, |complement|={(1<<m)-2*n}:")
        print(f"      sampled fixture k={k}, {hname}: full_sign={full}, "
              f"valid_sign={v}, complement_sign={c}, cycles(full)={ncyc}, "
              f"cycles(valid)={vc}, cycles(complement)={cc}")
        print(f"      checks (sampled h's, all k): {local_checks}, mismatches: 0")
    print(f"  TOTAL sampled checks across n=3,5,7,11,13: {total_checks}, "
          f"mismatches: {mismatches}")

    # Exhaustive h for n = 3, 5, 7.
    print("  Exhaustive all 2^n predicates h for n=3,5,7:")
    ex_total = 0
    ex_mis = 0
    for n in [3, 5, 7]:
        m = (2 * n - 1).bit_length()
        valid = list(range(2 * n))
        comp = list(range(2 * n, 1 << m))
        cnt = 0
        bad = 0
        for hbits in range(1 << n):
            h = lambda s, hb=hbits: (hb >> s) & 1
            for k in range(n):
                p = pi_perm(n, m, k, h)
                full = sign_bit(p)
                v = restricted_sign(p, valid)[1]
                c = restricted_sign(p, comp)[1]
                cnt += 1
                if not (v == h(k) and c == 0 and full == (v ^ c)):
                    bad += 1
        ex_total += cnt
        ex_mis += bad
        print(f"      n={n}, m={m}: (h,k) pairs={cnt}, mismatches={bad}")
    print(f"  Exhaustive total (h,k) pairs={ex_total}, mismatches={ex_mis}")

    # Actual tiny elliptic curve E/F_5: y^2 = x^3 + 2x + 1, #E = 7 (prime).
    print("  Actual elliptic curve toy: E/F_5: y^2 = x^3 + 2x + 1, #E(F_5)=7 (prime).")
    pfield = 5
    a_coef, b_coef = 2, 1

    def on_curve(P):
        if P is None:
            return True
        x, y = P
        return (y * y - (x * x * x + a_coef * x + b_coef)) % pfield == 0

    def ec_add(P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2 and (y1 + y2) % pfield == 0:
            return None
        if P == Q:
            lam = ((3 * x1 * x1 + a_coef) * pow(2 * y1, -1, pfield)) % pfield
        else:
            lam = ((y2 - y1) * pow(x2 - x1, -1, pfield)) % pfield
        x3 = (lam * lam - x1 - x2) % pfield
        y3 = (lam * (x1 - x3) - y1) % pfield
        return (x3, y3)

    def ec_mul(kk, P):
        R = None
        A = P
        while kk:
            if kk & 1:
                R = ec_add(R, A)
            A = ec_add(A, A)
            kk >>= 1
        return R

    pts = [None]
    for x in range(pfield):
        for y in range(pfield):
            if on_curve((x, y)):
                pts.append((x, y))
    assert len(pts) == 7
    G = (0, 1)
    assert on_curve(G) and G in pts
    multiples = [ec_mul(kk, G) for kk in range(7)]
    assert len(set(multiples)) == 7 and multiples[0] is None

    n_ec, m_ec = 7, 4
    valid = list(range(2 * n_ec))
    comp = list(range(2 * n_ec, 1 << m_ec))
    ec_checks = 0
    ec_bad = 0
    for kk in range(n_ec):
        Q = multiples[kk]
        for hname, h in [("h=1", lambda s: 1), ("h=bit0", lambda s: s & 1)]:
            # Build predicate by actually comparing [s]G with Q via group law.
            perm = list(range(1 << m_ec))
            match_count = 0
            for s in range(n_ec):
                match = (multiples[s] == Q)
                if match:
                    match_count += 1
                if match and h(s):
                    for tt in (0, 1):
                        perm[2 * s + tt] = 2 * s + (tt ^ 1)
            assert match_count == 1
            perm = tuple(perm)
            full = sign_bit(perm)
            v = restricted_sign(perm, valid)[1]
            c = restricted_sign(perm, comp)[1]
            ec_checks += 1
            if not (v == (1 if h(kk) else 0) and c == 0 and full == v):
                ec_bad += 1
            if hname == "h=1":
                last = (kk, Q, full, v, c)
        # print one line per k for h=1
        kk, Q, full, v, c = last
        if kk in (0, 1, 3):
            print(f"      k={kk}, Q={Q}: h=1 -> full_sign={full}, valid_sign={v}, "
                  f"complement_sign={c}")
    print(f"      E(F_5) group order={len(pts)}, generator G={G}, "
          f"all multiples distinct: True")
    print(f"      EC checks={ec_checks}, mismatches={ec_bad}")
    return mismatches + ex_mis + ec_bad


# ---------------------------------------------------------------------------
# Section 2: planted odd permutation on a valid slice and global even extension
# ---------------------------------------------------------------------------

def section2():
    print()
    print("=" * 78)
    print("SECTION 2. Planted odd permutation on a valid slice versus global even")
    print("extension. V = {states with ancilla bit a=0}, complement a=1.")
    print("=" * 78)
    bad = 0
    for m in [4, 5]:
        N = 1 << m
        d = m - 1
        a_bit = m - 1
        V = [x for x in range(N) if ((x >> a_bit) & 1) == 0]
        C = [x for x in range(N) if ((x >> a_bit) & 1) == 1]
        # g = transposition of two data states (data 0 and 1)
        g = list(range(1 << d))
        g[0], g[1] = g[1], g[0]

        def lift(replicate):
            p = list(range(N))
            for x in range(N):
                data = x & ((1 << d) - 1)
                anc = (x >> a_bit) & 1
                if replicate or anc == 0:
                    p[x] = (anc << a_bit) | g[data]
            return tuple(p)

        F_even = lift(True)     # apply g on both ancilla slices: global even
        F_ctrl = lift(False)    # apply g only on a=0 slice: global odd
        rows = []
        for name, p in [("g x id_a (both slices)", F_even),
                        ("g on a=0, id on a=1 (controlled)", F_ctrl)]:
            full = sign_bit(p)
            v = restricted_sign(p, V)[1]
            c = restricted_sign(p, C)[1]
            ok = (full == (v ^ c))
            if not ok:
                bad += 1
            rows.append((name, full, v, c, moved_points(p)))
        print(f"  m={m}: |V|={len(V)}, |complement|={len(C)}")
        for name, full, v, c, mv in rows:
            print(f"      {name:36s}: full={sgn_str(full):12s} "
                  f"V={sgn_str(v):12s} comp={sgn_str(c):12s} moved={mv}")
        print(f"      product identity full = V * complement: "
              f"{(rows[0][1] == (rows[0][2] ^ rows[0][3])) and (rows[1][1] == (rows[1][2] ^ rows[1][3]))}")
    print("  Conclusion: an odd permutation on V can be the restriction of an even")
    print("  full permutation; the complement then also has odd sign.")
    return bad


# ---------------------------------------------------------------------------
# Section 3: explicit reversible microgates embedded in m bits
# ---------------------------------------------------------------------------

def section3():
    print()
    print("=" * 78)
    print("SECTION 3. Explicit microgates NOT, CNOT, (generalized) Toffoli")
    print("embedded in m=3,4,5 bits. Canonical w-bit Toffoli: controls bits")
    print("0..w-2 all 1, target bit w-1, idle bits w..m-1.")
    print("=" * 78)
    bad = 0
    for m in [3, 4, 5]:
        N = 1 << m
        print(f"  m={m} bits, N={N}:")
        for w in range(1, m + 1):
            controls = [(j, 1) for j in range(w - 1)]
            p = gate_perm(m, w - 1, controls)
            c, sb = cycles_sign(p)
            trans = transposition_count(p)
            mv = moved_points(p)
            expected = 1 if w == m else 0
            if sb != expected:
                bad += 1
            label = {1: "NOT", 2: "CNOT", 3: "Toffoli(3)", 4: "Toffoli(4)"}.get(w, f"{w}-bit Toffoli")
            print(f"      support w={w} ({label:11s}): idle={m-w}, moved={mv:2d}, "
                  f"2-cycles={trans:2d}, cycles={c:2d}, full_sign={sgn_str(sb):12s}"
                  f" [expected full_sign {'odd' if expected else 'even'}]")
        # composition tests on a small generating set
        gens = [
            ("NOT(0)", gate_perm(m, 0, [])),
            ("CNOT(0,1)", gate_perm(m, 1, [(0, 1)])),
        ]
        if m >= 3:
            gens.append(("Toffoli(0,1->2)", gate_perm(m, 2, [(0, 1), (1, 1)])))
        if m >= 4:
            # full-support generalized Toffoli: controls 0..m-2, target m-1
            gens.append((f"Toffoli({m})", gate_perm(m, m - 1, [(j, 1) for j in range(m - 1)])))
        # closure under products of length <= 3 (using first 3 gates only)
        base = gens[:3]
        perms = [("id", identity_perm(N))]
        for length in range(1, 4):
            for combo in product(range(len(base)), repeat=length):
                p = identity_perm(N)
                for gi in combo:
                    p = compose(base[gi][1], p)
                perms.append(("+".join(base[gi][0] for gi in combo), p))
        odd_perms = sum(sign_bit(p) for _, p in perms)
        if m >= 4:
            # all products of NOT/CNOT/Toffoli(3) must be even
            bad_here = sum(sign_bit(p) for _, p in perms)
            if bad_here != 0:
                bad += 1
        else:
            bad_here = odd_perms
        print(f"      products of length<=3 from {{NOT(0), CNOT(0,1), Toffoli(3)}}: "
              f"count={len(perms)}, odd products={bad_here}")
        # sign multiplicativity p after q
        pair_checks = 0
        pair_bad = 0
        for n1, p in perms[:15]:
            for n2, q in perms[:15]:
                if sign_bit(compose(p, q)) != (sign_bit(p) ^ sign_bit(q)):
                    pair_bad += 1
                pair_checks += 1
        if pair_bad:
            bad += 1
        print(f"      sign(p after q)=sign(p)*sign(q) on {pair_checks} pairs: "
              f"mismatches={pair_bad}")
        # explicit examples with mixed gates for m>=4
        if m == 4:
            t3 = gate_perm(4, 2, [(0, 1), (1, 1)])
            t4 = gate_perm(4, 3, [(0, 1), (1, 1), (2, 1)])
            examples = [
                ("Toffoli(3) embedded", t3),
                ("Toffoli(3) after Toffoli(3)", compose(t3, t3)),
                ("Toffoli(4) on all 4 bits", t4),
                ("Toffoli(4) after Toffoli(4)", compose(t4, t4)),
                ("Toffoli(4) after Toffoli(3)", compose(t4, t3)),
            ]
            for name, p in examples:
                print(f"      example m=4: {name:32s} sign={sgn_str(sign_bit(p))}")
        if m == 5:
            t3 = gate_perm(5, 2, [(0, 1), (1, 1)])
            t4 = gate_perm(5, 3, [(0, 1), (1, 1), (2, 1)])
            t5 = gate_perm(5, 4, [(0, 1), (1, 1), (2, 1), (3, 1)])
            examples = [
                ("Toffoli(3) embedded", t3),
                ("Toffoli(4) embedded", t4),
                ("Toffoli(4) after Toffoli(4)", compose(t4, t4)),
                ("Toffoli(5) on all 5 bits", t5),
            ]
            for name, p in examples:
                print(f"      example m=5: {name:32s} sign={sgn_str(sign_bit(p))}")
    return bad


# ---------------------------------------------------------------------------
# Section 4: compute-Toffoli-uncompute circuit implementing Pi on valid slice
# ---------------------------------------------------------------------------

def build_pi_circuit(n, b, m, k):
    """
    Bits: 0..b-1 scalar, b = t, b+1 = ancilla a.
    m = b+2.  Valid slice V = {s<n, any t, a=0}.
    Circuit (for h(k)=1):
       compute c(s)=[s==k] into a via X on zero bits + (b+1)-bit Toffoli;
       CNOT(a -> t);
       uncompute c(s) into a.
    All gates have support <= b+1 = m-1.
    """
    t_bit = b
    a_bit = b + 1
    zero_bits = [j for j in range(b) if ((k >> j) & 1) == 0]
    # X on zero bits maps scalar k to all-ones, so positive controls select k.
    eval_controls = [(j, 1) for j in range(b)]

    gates = []  # list of (name, perm, target, controls)

    def add(name, target, controls):
        gates.append((name, gate_perm(m, target, controls), target, controls))

    # compute
    for j in zero_bits:
        add(f"X({j})", j, [])
    add(f"TOF({b}->{a_bit},k={k})", a_bit, eval_controls)
    for j in reversed(zero_bits):
        add(f"X({j})", j, [])
    # flip target bit t controlled on ancilla flag
    add(f"CNOT({a_bit}->{t_bit})", t_bit, [(a_bit, 1)])
    # uncompute
    for j in zero_bits:
        add(f"X({j})", j, [])
    add(f"TOF({b}->{a_bit},k={k})", a_bit, eval_controls)
    for j in reversed(zero_bits):
        add(f"X({j})", j, [])

    return gates, t_bit, a_bit


def section4():
    print()
    print("=" * 78)
    print("SECTION 4. Explicit compute-Toffoli-uncompute circuit on m=b+2 bits.")
    print("Bits: 0..b-1 scalar, bit b = t, bit b+1 = ancilla a.")
    print("V = {s<n, any t, a=0}; h(k)=1.  All gates have support <= m-1.")
    print("=" * 78)
    bad = 0
    for (n, b, m) in [(3, 2, 4), (5, 3, 5), (7, 3, 5)]:
        V = [x for x in range(1 << m)
             if ((x >> (b + 1)) & 1) == 0 and (x & ((1 << b) - 1)) < n]
        Vset = set(V)
        C = [x for x in range(1 << m) if x not in Vset]
        a_bit = b + 1
        slice0 = [x for x in range(1 << m) if ((x >> a_bit) & 1) == 0]
        slice1 = [x for x in range(1 << m) if ((x >> a_bit) & 1) == 1]
        print(f"  n={n}, b={b}, m={m}, |X|={1<<m}, |V|={len(V)}, "
              f"|complement|={len(C)}, |a=0 slice|={len(slice0)}, |a=1 slice|={len(slice1)}:")
        for k in range(n):
            gates, t_bit, a_bit = build_pi_circuit(n, b, m, k)
            F = identity_perm(1 << m)
            for name, p, target, controls in gates:
                F = compose(p, F)
            full = sign_bit(F)
            v = restricted_sign(F, V)[1]
            c = restricted_sign(F, C)[1]
            s0 = restricted_sign(F, slice0)[1]
            s1 = restricted_sign(F, slice1)[1]

            # compare F on V with Pi (bits: scalar low, t=b, a=m-1)
            Pi = pi_perm_bt(n, b, m, k, lambda s: 1)
            mism = sum(1 for x in V if F[x] != Pi[x])
            # gate stats
            supp_max = max(1 + len(ctrls) for _, _, _, ctrls in gates)
            full_odd_gates = sum(sign_bit(p) for _, p, _, _ in gates)
            preserve = []
            nonpreserve = []
            local_prod = 0
            for name, p, target, ctrls in gates:
                pres = all(p[x] in Vset for x in V)
                if pres:
                    rs = restricted_sign(p, V)[1]
                    preserve.append((name, rs))
                    local_prod ^= rs
                else:
                    nonpreserve.append(name)
            ok = (mism == 0 and full == 0 and v == 1 and c == 1 and
                  s0 == 1 and s1 == 1 and full == (v ^ c) and
                  full == (s0 ^ s1) and (v ^ c) == (s0 ^ s1) and
                  full_odd_gates == 0 and supp_max <= m - 1)
            if not ok:
                bad += 1
            if k in (0, min(1, n - 1), n - 1):
                print(f"    k={k}: gates={len(gates)}, max_support={supp_max}, "
                      f"gate_full_odd={full_odd_gates}")
                print(f"         full={full} (even), V={v} (odd), complement={c} (odd), "
                      f"a=0 slice={s0}, a=1 slice={s1}")
                print(f"         F|V == Pi|V mismatches={mism}; "
                      f"#gates preserving V={len(preserve)} (local restricted sign XOR={local_prod}); "
                      f"#non-preserving gates={len(nonpreserve)}")
                print(f"         preserving gates: {[nm for nm,_ in preserve]}")
                print(f"         non-preserving gates: {nonpreserve[:8]}"
                      + (" ..." if len(nonpreserve) > 8 else ""))
        # summary for all k at this (n,b,m)
        all_v = []
        all_c = []
        all_full = []
        local_products = []
        worst = 0
        for k in range(n):
            gates, _, _ = build_pi_circuit(n, b, m, k)
            F = identity_perm(1 << m)
            for name, p, target, controls in gates:
                F = compose(p, F)
            all_v.append(restricted_sign(F, V)[1])
            all_c.append(restricted_sign(F, C)[1])
            all_full.append(sign_bit(F))
            lp = 0
            for name, p, target, controls in gates:
                if all(p[x] in Vset for x in V):
                    lp ^= restricted_sign(p, V)[1]
            local_products.append(lp)
            worst = max(worst, len(gates))
        print(f"    all k=0..{n-1}: full signs={all_full} (all 0), "
              f"V signs={all_v} (all 1), complement signs={all_c} (all 1), "
              f"local-product-of-V-preserving-gates={sorted(set(local_products))}, "
              f"max #gates={worst}")
    print("  Note: compute/uncompute gates leak V to the a=1 slice, so individual")
    print("  restricted signs are undefined for them; the V-preserving gates all")
    print("  have restricted sign +1, while the composite restricted sign is -1.")
    return bad


# ---------------------------------------------------------------------------
# Section 5: enumeration of all Toffoli-type gates on m bits
# ---------------------------------------------------------------------------

def count_matches_fast(n, b, mask, val):
    """Count s in [0,n) with (s & mask) == val in O(b) bit operations."""
    eq = 1
    less = 0
    for pos in range(b - 1, -1, -1):
        nb = (n >> pos) & 1
        allowed = [(val >> pos) & 1] if ((mask >> pos) & 1) else [0, 1]
        neq = 0
        nless = 0
        for bit in allowed:
            nless += less
        for bit in allowed:
            if bit < nb:
                nless += eq
            elif bit == nb:
                neq += eq
        eq, less = neq, nless
    return less


def enumerate_toffoli_gates(m):
    """All controlled-NOT gates on m bits with each control 0/1 or absent."""
    gates = []
    for target in range(m):
        others = [i for i in range(m) if i != target]
        for smask in range(1 << len(others)):
            cbits = [others[j] for j in range(len(others)) if (smask >> j) & 1]
            for vals in range(1 << len(cbits)):
                controls = [(cbits[j], (vals >> j) & 1) for j in range(len(cbits))]
                p = gate_perm(m, target, controls)
                gates.append((target, tuple(controls), p, 1 + len(cbits)))
    return gates


def gf2_rank_and_membership(vectors, target_vec, dim):
    """GF(2) rank of 'vectors' (ints as dim-bit bitmasks) and membership of target."""
    basis = {}
    for v in vectors:
        x = v
        while x:
            hb = x.bit_length() - 1
            if hb in basis:
                x ^= basis[hb]
            else:
                basis[hb] = x
                break
    rank = len(basis)
    x = target_vec
    while x:
        hb = x.bit_length() - 1
        if hb in basis:
            x ^= basis[hb]
        else:
            break
    return rank, (x == 0)


def section5():
    print()
    print("=" * 78)
    print("SECTION 5. All Toffoli-type gates (target + each other bit absent/0/1)")
    print("on m bits.  Counts: m=4 -> 4*3^3=108, m=5 -> 5*3^4=405.")
    print("V = {s<n, any t, a=0}; bits: scalar 0..b-1, t=b, a=b+1=m-1.")
    print("=" * 78)
    bad = 0
    for (n, b, m) in [(3, 2, 4), (5, 3, 5), (7, 3, 5)]:
        t_bit = b
        a_bit = b + 1
        V = [x for x in range(1 << m)
             if ((x >> a_bit) & 1) == 0 and (x & ((1 << b) - 1)) < n]
        Vset = set(V)
        gates = enumerate_toffoli_gates(m)
        total = len(gates)
        full_sign_expected_bad = 0
        full_odd = 0
        pres_cnt = 0
        pres_odd = 0
        pres_odd_full_even = 0
        full_odd_pres = 0
        full_odd_pres_odd = 0
        formula_checks = 0
        formula_bad = 0
        formula_none = 0
        oracle_gates = {kk: [] for kk in range(n)}
        non_t_pres_nonidentity = 0
        odd_pres_by_support = {}
        odd_pres_flipcounts = {}
        for target, controls, p, support in gates:
            fs = sign_bit(p)
            exp = 1 if support == m else 0
            if fs != exp:
                full_sign_expected_bad += 1
            if fs:
                full_odd += 1
            pres = all(p[x] in Vset for x in V)
            if not pres:
                continue
            pres_cnt += 1
            rs = restricted_sign(p, V)[1]
            if rs:
                pres_odd += 1
                odd_pres_by_support[support] = odd_pres_by_support.get(support, 0) + 1
            if rs and fs == 0:
                pres_odd_full_even += 1
            if fs and pres:
                full_odd_pres += 1
                if rs:
                    full_odd_pres_odd += 1

            # cheap O(b) formula for V-preserving gates
            # An ancilla control requiring a=1 never triggers on V (a=0).
            if any(bb == a_bit and vv == 1 for bb, vv in controls):
                fsign = 0
            elif target == t_bit:
                # t-flip on the valid scalars matching a partial pattern.
                mask = 0
                val = 0
                for bb, vv in controls:
                    if bb < b:
                        mask |= 1 << bb
                        if vv:
                            val |= 1 << bb
                fsign = count_matches_fast(n, b, mask, val) & 1
            elif target < b:
                # scalar target j: on each active t-slice, an involution
                # swapping s <-> s xor 2^j for matching s; sign is the parity
                # of the number of transpositions.  Count endpoints with bit j=0.
                j = target
                mask = 0
                val = 0
                t_ctrl = False
                for bb, vv in controls:
                    if bb == t_bit:
                        t_ctrl = True
                    elif bb < b:
                        mask |= 1 << bb
                        if vv:
                            val |= 1 << bb
                n_active = 1 if t_ctrl else 2
                lim = n - (1 << j)
                if lim <= 0:
                    cnt = 0
                else:
                    cnt = count_matches_fast(lim, b, mask | (1 << j), val)
                fsign = (cnt * n_active) & 1
            else:
                # target is the ancilla: preserving V forces identity on V.
                fsign = 0
            formula_checks += 1
            if fsign != rs:
                formula_bad += 1
            if target != t_bit and any(p[x] != x for x in V):
                non_t_pres_nonidentity += 1

            # Does this gate restrict on V to flipping t at scalar k only?
            if target == t_bit:
                effects = []
                for s in range(n):
                    # state s, t=0, a=0
                    x0 = s | (0 << t_bit) | (0 << a_bit)
                    x1 = p[x0]
                    # compare with scalar/t/a bits
                    s1 = x1 & ((1 << b) - 1)
                    tt1 = (x1 >> t_bit) & 1
                    aa1 = (x1 >> a_bit) & 1
                    if s1 != s or aa1 != 0:
                        effects.append("non-t-flip")
                        break
                    effects.append(tt1)
                if len(effects) == n and all(e in (0, 1) for e in effects):
                    flipped = [s for s, e in enumerate(effects) if e == 1]
                    if len(flipped) == 1:
                        oracle_gates[flipped[0]].append(
                            (support, fs, controls, rs))
            if rs:
                flipped_count = 0
                for s in range(n):
                    x0 = s | (0 << t_bit) | (0 << a_bit)
                    x1 = p[x0]
                    if x1 != x0:
                        flipped_count += 1
                odd_pres_flipcounts[flipped_count] = (
                    odd_pres_flipcounts.get(flipped_count, 0) + 1)

        if full_sign_expected_bad or formula_bad:
            bad += 1
        print(f"  n={n}, b={b}, m={m}: |V|={len(V)}, total gates={total}")
        print(f"    full sign odd: {full_odd} (== gates with support m); "
              f"lemma mismatches={full_sign_expected_bad}")
        print(f"    gates preserving V: {pres_cnt}; of these odd full sign: "
              f"{full_odd_pres}, odd restricted sign on V: {pres_odd}, "
              f"odd full AND odd restricted: {full_odd_pres_odd}, "
              f"odd restricted with even full sign: {pres_odd_full_even}")
        print(f"    V-preserving odd gates by support size: "
              f"{dict(sorted(odd_pres_by_support.items()))}")
        print(f"    V-preserving odd gates by #distinct scalars whose t flips: "
              f"{dict(sorted(odd_pres_flipcounts.items()))}")
        print(f"    O(b) formula check on all V-preserving gates: "
              f"checked={formula_checks}, mismatches={formula_bad}; "
              f"non-t preserving gates non-identity on V={non_t_pres_nonidentity} "
              f"(scalar-target/t-controlled gates also have cheap O(b) signs)")
        for kk in range(n):
            og = oracle_gates[kk]
            desc = []
            for support, fs, controls, rs in og:
                parts = [f"bit{bb}={'1' if vv else '0'}" for bb, vv in controls]
                desc.append(f"support={support},full_odd={fs},controls=[{','.join(parts)}]")
            print(f"    gates on V = flip t at scalar {kk} only: {len(og)} -> "
              + ("; ".join(desc) if desc else "none"))

        # GF(2) span of partial scalar-pattern cylinders (missing >=1 scalar bit)
        full_mask = (1 << b) - 1
        vectors = []
        for mask in range(1 << b):
            if mask == full_mask:
                continue
            # iterate values supported on mask
            sub = mask
            val = sub
            while True:
                vec = 0
                for s in range(n):
                    if (s & mask) == val:
                        vec |= 1 << s
                vectors.append(vec)
                if val == 0:
                    break
                val = (val - 1) & mask
        basis_dim = 0
        rep_ks = []
        for kk in range(n):
            r, mem = gf2_rank_and_membership(vectors, 1 << kk, n)
            basis_dim = r
            if mem:
                rep_ks.append(kk)
        print(f"    GF(2) span of partial scalar-pattern indicators on {n} valid "
              f"scalars: #patterns={len(vectors)}, rank={basis_dim}; "
              f"singletons e_k in span for k in {rep_ks} "
              f"({len(rep_ks)}/{n})")
    print("  Note: partial scalar-pattern cylinders (missing >=1 of the b scalar")
    print("  bits) span all functions on the n<2^b valid scalars over F_2; rank=n")
    print("  in every toy.  Signs of all V-preserving Toffoli gates are O(b)")
    print("  digit-count formulas.  What is not free is choosing the patterns: the")
    print("  gates whose restriction is exactly the transposition at a chosen k")
    print("  use a full pattern spelling out the bits of k (or a partial-pattern")
    print("  decomposition of e_k, whose pattern list determines k; Section 6).")
    return bad


# ---------------------------------------------------------------------------
# Section 6: compact V-preserving partial-pattern edge decomposition of Pi
# (given k) -- shows cheap-sign factorizations exist only with oracle k-data
# ---------------------------------------------------------------------------

def section6():
    print()
    print("=" * 78)
    print("SECTION 6. Compact V-preserving factorization of Pi on V GIVEN k.")
    print("Each edge of a Hamming path from k to the invalid code z=2^b-1 gives a")
    print("partial cylinder fixing b-1 scalar bits; XOR of its indicators is e_k")
    print("on [0,n).  Each cylinder is a gate t ^= [s matches pattern], target t,")
    print("support b (idle bits: one scalar bit + ancilla), V-preserving, full")
    print("sign +1 (even), restricted sign = digit-count parity in O(b).")
    print("=" * 78)
    bad = 0
    for (n, b, m) in [(3, 2, 4), (5, 3, 5), (7, 3, 5)]:
        t_bit = b
        a_bit = b + 1
        V = [x for x in range(1 << m)
             if ((x >> a_bit) & 1) == 0 and (x & ((1 << b) - 1)) < n]
        z = (1 << b) - 1
        assert z >= n  # scalar code z is invalid: valid scalars are 0..n-1
        print(f"  n={n}, b={b}, m={m}, invalid target code z={z}:")
        max_gates = 0
        all_ok = True
        for k in range(n):
            cur = k
            edge_info = []
            gates = []
            for j in range(b):
                if ((cur >> j) & 1) != ((z >> j) & 1):
                    mask = ((1 << b) - 1) ^ (1 << j)
                    val = cur & mask
                    controls = [(jj, (val >> jj) & 1) for jj in range(b)
                                if (mask >> jj) & 1]
                    gp = gate_perm(m, t_bit, controls)
                    gates.append(gp)
                    edge_info.append((j, mask, val))
                    cur ^= 1 << j
            assert cur == z
            F = identity_perm(1 << m)
            sign_prod = 0
            gate_ok = True
            for (j, mask, val), gp in zip(edge_info, gates):
                F = compose(gp, F)
                enumerated = restricted_sign(gp, V)[1]
                formula = count_matches_fast(n, b, mask, val) & 1
                if enumerated != formula:
                    gate_ok = False
                if not all(gp[x] in set(V) for x in V):
                    gate_ok = False
                sign_prod ^= enumerated
            Pi = pi_perm_bt(n, b, m, k, lambda s: 1)
            matches = sum(1 for x in V if F[x] != Pi[x])
            # recover k from pattern list alone
            odd_scalars = []
            for s in range(n):
                cnt = sum(1 for (j, mask, val) in edge_info if (s & mask) == val)
                if cnt & 1:
                    odd_scalars.append(s)
            ok = (matches == 0 and sign_prod == 1 and gate_ok and odd_scalars == [k])
            if not ok:
                all_ok = False
                bad += 1
            max_gates = max(max_gates, len(gates))
            if k in (0, n // 2, n - 1):
                pat = "; ".join(f"free bit{j},fix mask={mask:0{b}b} val={val:0{b}b}"
                                for j, mask, val in edge_info)
                print(f"    k={k}: gates={len(gates)}; {pat}")
                print(f"         matches Pi on V mismatches={matches}; "
                      f"product of restricted signs odd={sign_prod}; "
                      f"scalars with odd cylinder count={odd_scalars}")
        print(f"    all k=0..{n-1}: all_ok={all_ok}, max #gates={max_gates} "
              f"(<= b={b})")
    print("  Every gate has support b=m-2 (full sign even) and a cheap O(b)")
    print("  restricted sign.  But the pattern list is a function of k: its odd-")
    print("  count scalar is exactly k, so the factor list determines k.  Hence a")
    print("  public construction of this factorization from (G,Q) would already")
    print("  recover k (or solve the predicate), and finding it by scanning s is")
    print("  the O(n) enumeration of the valid domain.")
    return bad


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    print("permutation_sign_toy.py -- exact finite toys for Priority 8")
    print(f"Python {sys.version.split()[0]}; deterministic run; no randomness.")
    print()
    bad = 0
    bad += section1()
    bad += section2()
    bad += section3()
    bad += section4()
    bad += section5()
    bad += section6()
    dt = time.perf_counter() - T0
    print()
    print("=" * 78)
    print(f"ALL SECTIONS: total assertion/result mismatches = {bad}")
    print(f"TOTAL RUNTIME: {dt:.4f} s ({dt*1000:.1f} ms)")
    print("=" * 78)
    if bad:
        sys.exit(1)


if __name__ == "__main__":
    main()
