#!/usr/bin/env python3
"""
Tiny falsifiable experiments for the m=2 characteristic-p section/extraction
follow-up.  Exact arithmetic mod p; p <= 17 (plus one p=101 resultant check);
synthetic S_3 on y^2 = x^3 + a x + b (default a=b=1), A subset F_p, B <= 3.

What is measured:
  1. Exactness of sequential one-variable-at-a-time binary decimation
     (Bostan-Mori in z1, then univariate BM in z2) against brute grid count,
     and the exact multidegree / support growth during z1 decimation.
  2. Full simultaneous m=2 sign-halving multidegree growth vs sequential.
  3. Partial-fraction split of 1/S_T^*(z1,z2) in z1 over F_p(z2): exact
     numerator/denominator degrees of h_n(z2)=[z1^n] 1/S_T^* for n=p-2,2p-2,
     showing linear-in-p degree growth of the algebraic-pole ('curve') part.
  4. Symmetry: the needed section is diagonal r=(p-2,p-2) and numerator is
     symmetric; diagonal-section orbit span vs full/symmetric ambient dims.
  5. Resultant/product-tree zero decision for m=2, independent of p, matched
     against brute force (all T for tiny p, selected T on T101 p=101).
No existing files modified.  Not a DLP solver; no O(n^(1/3)) claim.
"""
from __future__ import annotations
import itertools
import math
import time

START = time.perf_counter()


# ----------------------------------------------------------------------------
# S_3 and sparse bivariate polynomials
# ----------------------------------------------------------------------------
def s3_terms(p, a=1, b=1, T=0):
    """S_3(x,y,T) = (x-y)^2 T^2 -2((x+y)(xy+a)+2b)T + (xy-a)^2 -4b(x+y)."""
    d = {}
    def add(i, j, v):
        v %= p
        if v:
            d[(i, j)] = (d.get((i, j), 0) + v) % p
    T %= p
    add(2, 0, T * T); add(1, 1, -2 * T * T); add(0, 2, T * T)
    add(2, 1, -2 * T); add(1, 2, -2 * T)
    add(1, 0, -2 * a * T); add(0, 1, -2 * a * T)
    add(0, 0, -4 * b * T)
    add(2, 2, 1); add(1, 1, -2 * a); add(0, 0, a * a)
    add(1, 0, -4 * b); add(0, 1, -4 * b)
    return {e: c for e, c in d.items() if c % p}


def sstar_terms(p, a=1, b=1, T=0):
    """Reversed S_T^*(z1,z2)=z1^2 z2^2 S_T(1/z1,1/z2), bidegree (2,2)."""
    out = {}
    for (i, j), c in s3_terms(p, a, b, T).items():
        ne = (2 - i, 2 - j)
        out[ne] = (out.get(ne, 0) + c) % p
    return {e: c for e, c in out.items() if c}


def bmul(A, B, p):
    out = {}
    for (i, j), c in A.items():
        if not c:
            continue
        for (k, l), d in B.items():
            if d:
                e = (i + k, j + l)
                out[e] = (out.get(e, 0) + c * d) % p
    return {e: c for e, c in out.items() if c}


def tensor_uni(poly, m, p):
    res = {(0,) * m: 1}
    for axis in range(m):
        new = {}
        for e, c in res.items():
            for k, v in enumerate(poly):
                if v:
                    ne = list(e); ne[axis] += k; ne = tuple(ne)
                    new[ne] = (new.get(ne, 0) + c * v) % p
        res = {e: c for e, c in new.items() if c}
    return res


def bmul_tuple(A, B, p):
    out = {}
    for e, c in A.items():
        if not c:
            continue
        for f, d in B.items():
            if d:
                ne = tuple(x + y for x, y in zip(e, f))
                out[ne] = (out.get(ne, 0) + c * d) % p
    return {e: c for e, c in out.items() if c}


# ----------------------------------------------------------------------------
# Univariate polynomials over F_p (ascending coefficient lists)
# ----------------------------------------------------------------------------
def utrim(a, p):
    a = [x % p for x in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def umul(a, b, p):
    if not a or not b:
        return [0]
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] = (out[i + j] + x * y) % p
    return utrim(out, p)


def uadd(a, b, p):
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(n):
        out[i] = ((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p
    return utrim(out, p)


def uscale(a, c, p):
    return utrim([(x * c) % p for x in a], p)


def udivmod(a, b, p):
    a = utrim(a[:], p); b = utrim(b[:], p)
    assert any(b)
    if len(a) < len(b):
        return [0], a
    inv = pow(b[-1], p - 2, p)
    q = [0] * (len(a) - len(b) + 1)
    r = a[:]
    for k in range(len(a) - len(b), -1, -1):
        coef = r[k + len(b) - 1] * inv % p
        q[k] = coef
        if coef:
            for j, bj in enumerate(b):
                r[k + j] = (r[k + j] - coef * bj) % p
    return utrim(q, p), utrim(r, p)


def ugcd(a, b, p):
    a = utrim(a, p); b = utrim(b, p)
    while any(b):
        _, r = udivmod(a, b, p)
        a, b = b, r
    if any(a):
        inv = pow(a[-1], p - 2, p)
        a = uscale(a, inv, p)
    return a


def upow(a, n, p):
    r = [1]
    base = a[:]
    while n:
        if n & 1:
            r = umul(r, base, p)
        base = umul(base, base, p)
        n >>= 1
    return r


def Q_P_A(A, p):
    Q = [1]
    for a in A:
        Q = umul(Q, [1, (-a) % p], p)
    P = [0]
    for i, _a in enumerate(A):
        prod = [1]
        for j, b in enumerate(A):
            if j != i:
                prod = umul(prod, [1, (-b) % p], p)
        if len(P) < len(prod):
            P += [0] * (len(prod) - len(P))
        for k, v in enumerate(prod):
            P[k] = (P[k] + v) % p
    return utrim(Q, p), utrim(P, p)


# ----------------------------------------------------------------------------
# Brute and sequential BM extraction
# ----------------------------------------------------------------------------
def eval_S(x, y, p, a=1, b=1, T=0):
    x %= p; y %= p
    num = (x - y) % p
    return ((num * num % p) * (T * T % p)
            - 2 * (((x + y) % p) * ((x * y + a) % p) + 2 * b) % p * T
            + (((x * y - a) % p) ** 2 - 4 * b * ((x + y) % p))) % p


def brute_zeros(p, A, a=1, b=1, T=0):
    z = 0
    for x in A:
        for y in A:
            if eval_S(x, y, p, a, b, T) == 0:
                z += 1
    return z


def build_den_num(p, A, a=1, b=1, T=0):
    Q, P = Q_P_A(A, p)
    Sstar = sstar_terms(p, a, b, T)
    H = bmul(tensor_uni(Q, 2, p), Sstar, p)
    N0 = tensor_uni(P, 2, p)
    Sstar_p = {(p * i, p * j): c for (i, j), c in Sstar.items()}
    Num = bmul(N0, Sstar_p, p)
    delta = [max(e[i] for e in H) for i in range(2)]
    return Q, P, Sstar, H, Num, delta


def ucoeff(P, Q, n, p):
    """[z^n] P(z)/Q(z) over F_p via binary BM (works for arbitrary P)."""
    P = utrim(P[:], p); Q = utrim(Q[:], p)
    while n > 0:
        Qneg = [(c if i % 2 == 0 else (-c) % p) for i, c in enumerate(Q)]
        N = umul(P, Qneg, p)
        D = umul(Q, Qneg, p)
        par = n & 1
        P = utrim([N[i] for i in range(par, len(N), 2)] or [0], p)
        Q = utrim([D[i] for i in range(0, len(D), 2)] or [0], p)
        n >>= 1
    return P[0] * pow(Q[0], p - 2, p) % p


def bicoeff_seq(P, Q, n1, n2, p, track=False):
    """[z1^n1 z2^n2] P/Q by sequential binary decimation in z1, then z2."""
    trace = []
    def rec(P, Q, n1):
        if track:
            d1 = max((e[0] for e in Q), default=0)
            d2 = max((e[1] for e in Q), default=0)
            p1 = max((e[0] for e in P), default=0)
            p2 = max((e[1] for e in P), default=0)
            trace.append((len(Q), len(P), d1, d2, p1, p2))
        if n1 == 0:
            return P, Q
        Qneg = {(i, j): (c if i % 2 == 0 else (-c) % p) for (i, j), c in Q.items()}
        N = bmul(P, Qneg, p)
        D = bmul(Q, Qneg, p)
        par = n1 & 1
        P2 = {}
        for (i, j), c in N.items():
            if (i & 1) == par:
                P2[(i // 2, j)] = (P2.get((i // 2, j), 0) + c) % p
        Q2 = {}
        for (i, j), c in D.items():
            if i & 1:
                if c % p:
                    raise AssertionError("denominator not even in z1")
            else:
                Q2[(i // 2, j)] = (Q2.get((i // 2, j), 0) + c) % p
        P2 = {e: c for e, c in P2.items() if c % p}
        Q2 = {e: c for e, c in Q2.items() if c % p}
        return rec(P2, Q2, n1 >> 1)
    P1, Q1 = rec(P, Q, n1)
    P0 = [(j, c) for (i, j), c in P1.items() if i == 0]
    Q0 = [(j, c) for (i, j), c in Q1.items() if i == 0]
    def to_list(pairs):
        if not pairs:
            return [0]
        L = [0] * (max(j for j, _ in pairs) + 1)
        for j, c in pairs:
            L[j] = (L[j] + c) % p
        return utrim(L, p)
    Pl = to_list(P0); Ql = to_list(Q0)
    val = ucoeff(Pl, Ql, n2, p)
    return val, trace, Pl, Ql


def full_sign_halving_degrees(H, steps, p):
    """Simultaneous m=2 sign-halving degree sequence for denominator H."""
    seq = []
    cur = H
    for _ in range(steps):
        d1 = max(e[0] for e in cur); d2 = max(e[1] for e in cur)
        seq.append((d1, d2, len(cur)))
        prod = {(0, 0): 1}
        for s1 in (1, -1):
            for s2 in (1, -1):
                Hf = {}
                for (i, j), c in cur.items():
                    cc = c
                    if s1 == -1 and (i & 1):
                        cc = (-cc) % p
                    if s2 == -1 and (j & 1):
                        cc = (-cc) % p
                    if cc:
                        Hf[(i, j)] = cc
                prod = bmul(prod, Hf, p)
        # substitute w_i = z_i^2
        nxt = {}
        for (i, j), c in prod.items():
            if (i & 1) or (j & 1):
                if c % p:
                    raise AssertionError("product not even")
            else:
                nxt[(i // 2, j // 2)] = c
        cur = nxt
    d1 = max(e[0] for e in cur); d2 = max(e[1] for e in cur)
    seq.append((d1, d2, len(cur)))
    return seq


# ----------------------------------------------------------------------------
# Partial fraction / curve-part rational degree measurement
# ----------------------------------------------------------------------------
def curve_reciprocal_degrees(p, a=1, b=1, T=0, ns=None):
    """Exact reduced degrees of h_n(z2)=[z1^n] 1/S_T^*(z1,z2) in F_p(z2)."""
    S = sstar_terms(p, a, b, T)
    c = [[0] * 3 for _ in range(3)]
    for (i, j), val in S.items():
        c[i][j] = val
    c0, c1, c2 = [utrim(x, p) for x in c]
    # h_n = u_n / c0^(n+1), u_{-1}=0, u_0=1, u_n=-(c1 u_{n-1} + c2 c0 u_{n-2})
    um1 = [0]; u0 = [1]
    us = {0: u0}
    h1 = umul(c2, c0, p)
    for n in range(1, max(ns) + 1):
        un = uadd(umul(c1, u0, p), umul(h1, um1, p), p)
        un = uscale(un, -1, p)
        us[n] = un
        um1, u0 = u0, un
    out = {}
    for n in ns:
        den = upow(c0, n + 1, p)
        g = ugcd(us[n], den, p)
        num_red, _ = udivmod(us[n], g, p)
        den_red, _ = udivmod(den, g, p)
        out[n] = (len(num_red) - 1, len(den_red) - 1, 2 * (n + 1))
    return c0, out


# ----------------------------------------------------------------------------
# Dense H^(p-1), diagonal section orbit, symmetry measurements
# ----------------------------------------------------------------------------
def pow_char_minus1_uni(Q, p):
    d = len(Q) - 1
    N = (p - 1) * d
    out = [0] * (N + 1)
    rhs = [0] * (N + 1)
    for i, c in enumerate(Q):
        if i * p <= N:
            rhs[i * p] = c
    for n in range(N + 1):
        v = rhs[n]
        for i in range(1, min(d, n) + 1):
            if Q[i]:
                v -= Q[i] * out[n - i]
        out[n] = v % p
    return out


def pow_star_pminus1(Sstar, p, dvec=(2, 2)):
    m = 2
    c0 = Sstar[(0, 0)]
    invc0 = pow(c0, p - 2, p)
    maxe = [dvec[i] * (p - 1) for i in range(m)]
    exps = list(itertools.product(*[range(x + 1) for x in maxe]))
    exps.sort(key=lambda e: sum(e))
    P = {}
    support = [(e, c) for e, c in Sstar.items() if any(ei != 0 for ei in e)]
    rhs = {tuple(p * ei for ei in e): c for e, c in Sstar.items()}
    for e in exps:
        v = rhs.get(e, 0)
        for se, sc in support:
            if se[0] <= e[0] and se[1] <= e[1]:
                pv = P.get((e[0] - se[0], e[1] - se[1]), 0)
                if pv:
                    v -= sc * pv
        v = (v % p) * invc0 % p
        if v:
            P[e] = v
    return P


def diagonal_section_orbit(p, A, a=1, b=1, T=0):
    Q, P_A = Q_P_A(A, p)
    Sstar = sstar_terms(p, a, b, T)
    H = bmul(tensor_uni(Q, 2, p), Sstar, p)
    delta = [max(e[i] for e in H) for i in range(2)]
    Qpow = pow_char_minus1_uni(Q, p)
    Spow = pow_star_pminus1(Sstar, p)
    Hpow = bmul(tensor_uni(Qpow, 2, p), Spow, p)
    N0 = tensor_uni(P_A, 2, p)
    D = delta[0] * delta[1]
    Dsym = delta[0] * (delta[0] + 1) // 2 if delta[0] == delta[1] else None
    exp_list = [(i, j) for i in range(delta[0]) for j in range(delta[1])]
    def apply_diag(v, r):
        out = []
        for (e1, e2) in exp_list:
            s = 0
            for (k1, k2), c in zip(exp_list, v):
                if not c:
                    continue
                idx = (p * e1 + r - k1, p * e2 + r - k2)
                if idx[0] < 0 or idx[1] < 0:
                    continue
                h = Hpow.get(idx, 0)
                if h:
                    s += c * h
            out.append(s % p)
        return out
    def basis_add(basis, v):
        w = v[:]
        for piv in sorted(basis):
            c = w[piv]
            if c:
                b = basis[piv]
                for j in range(piv, D):
                    if b[j]:
                        w[j] = (w[j] - c * b[j]) % p
        for j, x in enumerate(w):
            if x % p:
                inv = pow(w[j], p - 2, p)
                basis[j] = [(x * inv) % p for x in w]
                return True
        return False
    seed = [N0.get(e, 0) for e in exp_list]
    basis = {}
    basis_add(basis, seed)
    queue = [seed]
    qi = 0
    while qi < len(queue) and len(basis) < D:
        v = queue[qi]; qi += 1
        for r in range(p):
            img = apply_diag(v, r)
            if basis_add(basis, img):
                queue.append(img)
    return D, Dsym, len(basis), delta, len(Hpow)


# ----------------------------------------------------------------------------
# Resultant / product-tree zero decision, independent of p dependence
# ----------------------------------------------------------------------------
def resultant_decision(p, A, a=1, b=1, T=0):
    """R(x)=prod_{b in A} S_T(x,b); gcd(R,g_A) nontrivial iff some pair zero."""
    # product of quadratics in x
    R = [1]
    for bv in A:
        terms = s3_terms(p, a, b, T)
        q = [0, 0, 0]
        for (i, j), c in terms.items():
            q[i] = (q[i] + c * pow(bv, j, p)) % p
        R = umul(R, utrim(q, p), p)
    # g_A(x)=prod(x-a)
    g = [1]
    for av in A:
        g = umul(g, [(-av) % p, 1], p)
    gg = ugcd(R, g, p)
    return len(gg) - 1 > 0


def main():
    print("m=2 characteristic-p section/extraction follow-up toy (exact mod p)")
    print("Synthetic S_3 over y^2=x^3+a x+b (a=b=1) unless noted; not a DLP solver.\n")

    # ------------------------------------------------------------------
    # 1. Sequential BM exactness and degree growth
    # ------------------------------------------------------------------
    print("1. Sequential one-variable-at-a-time BM: exactness and degree growth")
    cases = [
        (5, [1, 2], 1), (7, [1, 2], 1), (11, [1, 2], 1),
        (7, [1, 2, 3], 1), (7, [1, 6], 1),  # last is subgroup {+-1}
        (5, [0, 1], 1),
    ]
    for p, A, T in cases:
        Q, P, Sstar, H, Num, delta = build_den_num(p, A, T=T)
        n = 2 * (p - 1)
        val, trace, Pf, Qf = bicoeff_seq(Num, H, n, n, p, track=True)
        zeros = brute_zeros(p, A, T=T)
        target = ((len(A) ** 2 - zeros) % p)
        ok = (val == target)
        print(f"  p={p:2d} B={len(A)} A={A} T={T}: delta={delta} n={n} "
              f"BM_sigma={val} target={target} ok={ok} "
              f"final_uni_deg(num,den)=({max(0,len(Pf)-1)},{max(0,len(Qf)-1)})")
        if p == 7 and A == [1, 2]:
            print("    z1-decimation trace (step: #Q,#P,degQ1,degQ2,degP1,degP2):")
            for t, rec in enumerate(trace):
                print(f"      step {t}: {rec}")

    # Compare final boxes: sequential vs dense H^(p-1) vs full sign-halving
    print("\n  Degree/box comparison (m=2, a=b=1, T=1, B=1 A=[1]):")
    for p in (5, 7, 11):
        Q, P, Sstar, H, Num, delta = build_den_num(p, [1], T=1)
        n = 2 * (p - 1)
        steps = n.bit_length()  # moves n to 0 via floor(n/2)
        val, trace, _, _ = bicoeff_seq(Num, H, n, n, p, track=True)
        final = trace[-1]
        seq_box = (final[2] + 1) * (final[3] + 1)
        dense_box = ((p - 1) * delta[0] + 1) * ((p - 1) * delta[1] + 1)
        full_seq = full_sign_halving_degrees(H, min(steps, 3), p)
        print(f"    p={p:2d} delta={delta} steps_needed={steps}: "
              f"seq_final_deg=({final[2]},{final[3]}) seq_box~{seq_box} "
              f"dense_Hpow_box={dense_box}")
        print(f"      sequential deg trace: {[(r[2], r[3]) for r in trace]}")
        print(f"      full simultaneous halving trace (up to 3 steps): {full_seq}")

    # ------------------------------------------------------------------
    # 2. Partial fraction curve-part degree growth
    # ------------------------------------------------------------------
    print("\n2. Partial-fraction curve reciprocal h_n(z2)=[z1^n]1/S_T^*(z1,z2)")
    print("   reduced numerator/denominator degrees in z2 (a=b=1,T=1):")
    for p in (5, 7, 11, 13):
        c0, out = curve_reciprocal_degrees(p, T=1, ns=[p - 2, 2 * p - 2])
        print(f"  p={p:2d}: c0(z2)={c0}  "
              + "  ".join(f"n={n}: deg(num,den)=({v[0]},{v[1]}) [unreduced_den<= {v[2]}]"
                          for n, v in out.items()))

    # Verify rational-pole exponent collapse: a^(2(p-1))=1 for a in F_p^*
    print("  Check a^(2(p-1)) mod p for a in F_p^* at p=11,13,17: "
          + str({p: all(pow(a, 2 * (p - 1), p) == 1 for a in range(1, p))
                 for p in (11, 13, 17)}))

    # ------------------------------------------------------------------
    # 3. Diagonal section / symmetry orbit
    # ------------------------------------------------------------------
    print("\n3. Symmetry: diagonal-section orbit vs full/symmetric ambient dims")
    for p, A, T in [(5, [1, 2], 1), (7, [1, 2], 1), (7, [1, 6], 1), (11, [1, 2], 1)]:
        D, Dsym, orbit, delta, hpow_terms = diagonal_section_orbit(p, A, T=T)
        print(f"  p={p:2d} B={len(A)} A={A} T={T}: delta={delta} Dfull={D} "
              f"Dsym={Dsym} diag_orbit_dim={orbit} Hpow_terms={hpow_terms}")

    # ------------------------------------------------------------------
    # 4. Resultant/product-tree zero decision, p-independent
    # ------------------------------------------------------------------
    print("\n4. Resultant product R(x)=prod_{b in A} S_T(x,b); gcd(R,g_A)!=1 decision")
    for p, A in [(11, [1, 2]), (13, [1, 2, 3]), (13, [1, 3, 9]), (17, [2, 5, 7])]:
        bad = 0
        succ = 0
        for T in range(p):
            truth = brute_zeros(p, A, T=T) > 0
            dec = resultant_decision(p, A, T=T)
            if truth != dec:
                bad += 1
            succ += int(truth)
        print(f"  p={p:2d} B={len(A)} A={A}: all T=0..{p-1}: "
              f"mismatches={bad}, reachable_T={succ}/{p}")
    # T101 fixture check (p=101, a=59, b=6)
    p, a, b = 101, 59, 6
    xs = []
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        # tiny brute quadratic residue char test
        if rhs == 0 or pow(rhs, (p - 1) // 2, p) == 1:
            xs.append(x)
    A = sorted(xs)[:5]
    bad = 0
    targets = list(range(12))
    for T in targets:
        # brute B^2=25 grid
        truth = brute_zeros(p, A, a=a, b=b, T=T) > 0
        dec = resultant_decision(p, A, a=a, b=b, T=T)
        if truth != dec:
            bad += 1
    print(f"  T101 p=101 a=59 b=6 B=5 A={A}: targets {targets}: mismatches={bad}")

    print(f"\nTotal runtime: {time.perf_counter() - START:.2f} s")
    print("No ECDLP algorithm, budget improvement, or O(n^(1/3)) claim is made.")


if __name__ == "__main__":
    main()
