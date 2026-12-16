#!/usr/bin/env python3
"""
Tiny falsifiable toy for Direction 4: characteristic-p zero indicator,
rational generating functions W_A(z), coefficient extraction / section
operators for bounded Semaev decomposition counts.

Scope / honesty labels:
  * Prime-field toy only.  p = 5,7,11,13,17 (synthetic Semaev S_3/S_4 on
    y^2 = x^3 + x + 1 reduced mod p) and a few p=101 / p=11 / p=5 brute
    checks on the workspace fixture T101 (a=59,b=6) or tiny stand-ins.
  * A is a subset of F_p (interval / multiplicative subgroup when B | p-1 /
    arbitrary).  For synthetic section tests A need not be an x-coordinate
    set of a curve; the polynomial identities are algebraic and exact.
  * m=2 (S_3) and m=3 (S_4) only; B <= 5.  Not m=5/6, not cryptographic,
    not a DLP solver and no O(n^(1/3)) claim.
  * All arithmetic is exact mod p.  The exact integer zero count is compared
    with (B^m - sum S(x)^(p-1)) mod p; where B^m >= p only the residue mod p
    is obtained from the characteristic-p formula (examples printed).
  * The section numerator state space has dimension prod_i deg_i(H) once the
    denominator H = (prod_i Q_A(z_i)) S_T^*(z) is fixed.  We compute the full
    p-scaled power H^(p-1) explicitly only for tiny p,B (toy sizes) and measure
    the section orbit/rank and dense support.  No existing file is modified.
"""

from __future__ import annotations

import itertools
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import inconsistency_certs_toy as ict

START = time.perf_counter()
_TERMS_CACHE = {}


def get_terms(m, a, b, p):
    key = (m, a, b, p)
    if key not in _TERMS_CACHE:
        _TERMS_CACHE[key] = ict.build_poly_terms(m, a, b, p)
    return _TERMS_CACHE[key]


def poly_mul_uni(a, b, p):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] = (out[i + j] + x * y) % p
    return out


def Q_P_A(A, p):
    """Q_A(z)=prod(1-az), W_A(z)=sum 1/(1-az)=P_A(z)/Q_A(z)."""
    Q = [1]
    for a in A:
        Q = poly_mul_uni(Q, [1, (-a) % p], p)
    P = [0] * max(1, len(Q))
    for i, _a in enumerate(A):
        prod = [1]
        for j, b in enumerate(A):
            if j != i:
                prod = poly_mul_uni(prod, [1, (-b) % p], p)
        if len(P) < len(prod):
            P += [0] * (len(prod) - len(P))
        for k, v in enumerate(prod):
            P[k] = (P[k] + v) % p
    while len(P) > 1 and P[-1] == 0:
        P.pop()
    return Q, P


def pow_char_minus1_uni(Q, p):
    """Q(z)^(p-1) = Q(z^p)/Q(z) as a polynomial; Q(0)=1."""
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


def s_star_terms(terms, m, p, T, dvec):
    """Coefficients of S_T^*(z)=z^dvec S_T(1/z), collapsing target T."""
    acc = {}
    T %= p
    tp = [1]
    maxT = max(exp[m] for exp, _ in terms)
    for _ in range(maxT):
        tp.append(tp[-1] * T % p)
    for exp, c in terms:
        c %= p
        if not c:
            continue
        coef = c * tp[exp[m]] % p
        if not coef:
            continue
        ne = tuple(dvec[i] - exp[i] for i in range(m))
        if any(x < 0 for x in ne):
            raise ValueError(("negative reversed exponent", ne, exp, dvec))
        acc[ne] = (acc.get(ne, 0) + coef) % p
    return {e: c for e, c in acc.items() if c}


def pow_star_pminus1(Sstar, p, dvec):
    """S^*(z)^(p-1) = S^*(z^p)/S^*(z), via total-degree recurrence."""
    m = len(dvec)
    c0 = Sstar.get((0,) * m, 0)
    if c0 == 0:
        raise ValueError("S_T^* constant term zero; need a different reversal/degree")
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
            if all(se[i] <= e[i] for i in range(m)):
                prev = tuple(e[i] - se[i] for i in range(m))
                pv = P.get(prev, 0)
                if pv:
                    v -= sc * pv
        v = (v % p) * invc0 % p
        if v:
            P[e] = v
    return P


def mul_dicts(A, B, p):
    out = {}
    for e, c in A.items():
        for f, d in B.items():
            ne = tuple(a + b for a, b in zip(e, f))
            out[ne] = (out.get(ne, 0) + c * d) % p
    return {e: c for e, c in out.items() if c}


def tensor_univariate(poly, m, p):
    res = {(0,) * m: 1}
    for axis in range(m):
        new = {}
        for e, c in res.items():
            for j, v in enumerate(poly):
                if v:
                    ne = list(e)
                    ne[axis] += j
                    ne = tuple(ne)
                    new[ne] = v * c % p
        res = new
    return res


def build_data(A, terms, m, p, T, dvec):
    Q, P = Q_P_A(A, p)
    Sstar = s_star_terms(terms, m, p, T, dvec)
    H = mul_dicts(tensor_univariate(Q, m, p), Sstar, p)
    Qpow = pow_char_minus1_uni(Q, p)
    Spow = pow_star_pminus1(Sstar, p, dvec)
    Hpow = mul_dicts(tensor_univariate(Qpow, m, p), Spow, p)
    N0 = tensor_univariate(P, m, p)
    Num = mul_dicts(N0, Hpow, p)
    # deg_i(H): number of numerator basis monomials in variable i is deg_i(H)
    delta = [max(e[i] for e in H) for i in range(m)]
    return Q, P, Sstar, H, Qpow, Spow, Hpow, N0, Num, delta


def sigma_via_sections(A, terms, m, p, T, dvec, data=None):
    """sum_{x in A^m} S_T(x)^(p-1) mod p via one multivariate section."""
    if data is None:
        data = build_data(A, terms, m, p, T, dvec)
    _Q, _P, Sstar, H, _Qpow, _Spow, Hpow, N0, Num, delta = data
    r = tuple((p - d) % p for d in dvec)
    U = {}
    for e in itertools.product(*[range(delta[i]) for i in range(m)]):
        idx = tuple(p * e[i] + r[i] for i in range(m))
        v = Num.get(idx, 0)
        if v:
            U[e] = v
    # Phi = U/H expanded only to the small box 0 <= k_i <= d_i-1
    h0 = H[(0,) * m]
    invh0 = pow(h0, p - 2, p)
    Hsupp = [(e, c) for e, c in H.items() if any(e)]
    ks = list(itertools.product(*[range(d) for d in dvec]))
    ks.sort(key=lambda e: sum(e))
    Phi = {}
    for k in ks:
        v = U.get(k, 0)
        for he, hc in Hsupp:
            if all(he[i] <= k[i] for i in range(m)):
                prev = tuple(k[i] - he[i] for i in range(m))
                pv = Phi.get(prev, 0)
                if pv:
                    v -= hc * pv
        v = (v % p) * invh0 % p
        if v:
            Phi[k] = v
    total = 0
    for alpha, c in Sstar.items():
        if all(alpha[i] < dvec[i] for i in range(m)):
            k = tuple(dvec[i] - 1 - alpha[i] for i in range(m))
            total += c * Phi.get(k, 0)
    return total % p


def one_step_sections(Num, p, delta, m):
    vecs = []
    for rvec in itertools.product(range(p), repeat=m):
        v = []
        for e in itertools.product(*[range(delta[i]) for i in range(m)]):
            idx = tuple(p * e[i] + rvec[i] for i in range(m))
            v.append(Num.get(idx, 0))
        vecs.append(v)
    return vecs


def rank_mod(vectors, D, p):
    basis = {}
    for v in vectors:
        w = v[:]
        for piv in sorted(basis):
            c = w[piv]
            if c:
                b = basis[piv]
                for j in range(piv, D):
                    if b[j]:
                        w[j] = (w[j] - c * b[j]) % p
        piv_new = None
        for j, x in enumerate(w):
            if x % p:
                piv_new = j
                break
        if piv_new is None:
            continue
        inv = pow(w[piv_new], p - 2, p)
        w = [(x * inv) % p for x in w]
        basis[piv_new] = w
    return len(basis)


def apply_sections_to_vec(vec, Hpow, exp_list, idx_of, delta, m, p):
    D = len(vec)
    outs = []
    for rvec in itertools.product(range(p), repeat=m):
        out = [0] * D
        for ei, e in enumerate(exp_list):
            s = 0
            for ki, k in enumerate(exp_list):
                c = vec[ki]
                if not c:
                    continue
                idx = tuple(p * e[i] + rvec[i] - k[i] for i in range(m))
                if any(x < 0 for x in idx):
                    continue
                h = Hpow.get(idx, 0)
                if h:
                    s += c * h
            out[ei] = s % p
        outs.append(out)
    return outs


def reachable_span(seed_vec, Hpow, delta, m, p):
    D = len(seed_vec)
    exp_list = list(itertools.product(*[range(delta[i]) for i in range(m)]))
    idx_of = {e: i for i, e in enumerate(exp_list)}
    basis = {}

    def add(v):
        w = v[:]
        for piv in sorted(basis):
            c = w[piv]
            if c:
                b = basis[piv]
                for j in range(piv, D):
                    if b[j]:
                        w[j] = (w[j] - c * b[j]) % p
        pivn = None
        for j, x in enumerate(w):
            if x % p:
                pivn = j
                break
        if pivn is None:
            return False
        inv = pow(w[pivn], p - 2, p)
        w = [(x * inv) % p for x in w]
        basis[pivn] = w
        return True

    queue = [seed_vec]
    add(seed_vec)
    qi = 0
    while qi < len(queue):
        v = queue[qi]
        qi += 1
        for img in apply_sections_to_vec(v, Hpow, exp_list, idx_of, delta, m, p):
            if add(img):
                queue.append(img)
        if len(queue) > D:
            break
    return len(basis)


def subgroup_elements(p, B):
    assert (p - 1) % B == 0
    elems = [x for x in range(1, p) if pow(x, B, p) == 1]
    assert len(elems) == B
    return elems


def main():
    print("Characteristic-p coefficient extraction / section toy (tiny p, m=2,3)")
    print("All arithmetic exact mod p; synthetic S_3/S_4 over y^2=x^3+x+1 unless noted.\n")

    # ------------------------------------------------------------------
    # A. Exact count identity and mod-p caveat checks
    # ------------------------------------------------------------------
    print("A. Zero-indicator identity C_T = B^m - sum_{A^m} S_T(x)^(p-1) (mod p)")
    # Actual fixture T101 for m=2 and m=3, tiny B, three targets
    for m, B in [(2, 2), (3, 2)]:
        p, a, b = 101, 59, 6
        terms = get_terms(m, a, b, p)
        xs = sorted(ict.curve_xs(p, a, b).keys())
        A = xs[:B]
        dvec = [2 ** (m - 1)] * m
        ok = 0
        for T in [0, 1, 2]:
            vals, zeros, _cond, _Delta = ict.eval_grid(terms, m, A, T, p)
            sigma_brute = sum(pow(v, p - 1, p) for v in vals) % p
            residue = (B ** m - sigma_brute) % p
            if residue == zeros % p:
                ok += 1
        print(f"  T101 p=101 m={m} B={B} A=x-coords(first {B}): identity matches "
              f"zeros mod p on {ok}/3 targets (bits: {', '.join(str(x) for x in A)})")

    # Signed / repeated x-coordinate sanity on T101 m=2 B=2
    p, a, b = 101, 59, 6
    terms2_101 = get_terms(2, a, b, p)
    xsdict = ict.curve_xs(p, a, b)
    A = sorted(xsdict)[:2]
    P1 = (A[0], xsdict[A[0]])
    P2 = (A[1], xsdict[A[1]])
    signed_x = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            Q1 = P1 if s1 == 1 else ict.eneg(P1, p)
            Q2 = P2 if s2 == 1 else ict.eneg(P2, p)
            R = ict.eadd(Q1, Q2, p, a)
            if R is not None:
                signed_x.append(R[0])
    for T in sorted(set(signed_x))[:2]:
        _vals, zeros, _c, _D = ict.eval_grid(terms2_101, 2, A, T, p)
        print(f"  T101 m=2 B=2 signed-sum target x={T}: grid zeros={zeros} "
              f"(ordered signed x tuples; includes repeated/sign branches)")

    # Mod-p ambiguity examples where count >= p / count is a multiple of p
    p, a, b = 11, 1, 1
    terms = get_terms(2, a, b, p)
    A = list(range(p))  # full F_11, B=11
    vals, zeros, _c, _D = ict.eval_grid(terms, 2, A, 0, p)
    sigma = sum(pow(v, p - 1, p) for v in vals) % p
    residue = (11 ** 2 - sigma) % p
    print(f"  Caveat1 p=11 m=2 A=F_11 (B=11) T=0: exact grid zeros={zeros}, "
          f"B^2-sum*S^(p-1) mod p={residue} (=zeros mod p); "
          f"difference={zeros - residue} (positive multiple of p)")
    p, a, b = 5, 1, 1
    terms = get_terms(3, a, b, p)
    A = [1, 2, 3, 4]
    vals, zeros, _c, _D = ict.eval_grid(terms, 3, A, 1, p)
    sigma = sum(pow(v, p - 1, p) for v in vals) % p
    residue = (4 ** 3 - sigma) % p
    print(f"  Caveat2 p=5 m=3 A={{1,2,3,4}} B=4 T=1: exact grid zeros={zeros}, "
          f"B^3-sum*S^(p-1) mod p={residue}; residue 0 cannot distinguish 10 zeros from 0")

    # ------------------------------------------------------------------
    # B. Section formula verification and state/transition measurements
    # ------------------------------------------------------------------
    print("\nB. Rational W_A / section extraction and state/transition dimensions")
    print("   delta=deg_i(H) (H=(prod Q_A(z_i))*S_T^*), Dstate=prod delta,")
    print("   box=prod((p-1)*delta_i+1) dense positions of H^(p-1),")
    print("   #sections=p^m, rank1=F_p-rank of one-step section numerators,")
    print("   orbit=reachable span from N0 under repeated sections (selected m=2).")
    cases = [
        (2, 5, 2, "interval", [1, 2], 1, False),
        (2, 7, 2, "interval", [1, 2], 1, True),
        (2, 11, 2, "interval", [1, 2], 1, True),
        (2, 13, 2, "interval", [1, 2], 1, True),
        (2, 17, 2, "interval", [1, 2], 1, False),
        (2, 13, 3, "interval", [1, 2, 3], 1, False),
        (2, 13, 3, "subgroup", subgroup_elements(13, 3), 1, False),
        (2, 13, 3, "arbitrary", [2, 5, 7], 1, False),
        (2, 11, 5, "subgroup", subgroup_elements(11, 5), 1, False),
        (2, 5, 2, "contains0", [0, 1], 1, False),
        (3, 5, 1, "interval", [1], 1, False),
        (3, 5, 2, "interval", [1, 2], 1, False),
        (3, 5, 2, "subgroup", [1, 4], 1, False),
        (3, 5, 2, "arbitrary", [2, 3], 1, False),
        (3, 7, 1, "interval", [1], 1, False),
    ]
    for m, p, B, typ, A, T, do_orbit in cases:
        terms = get_terms(m, 1, 1, p)
        dvec = [2 ** (m - 1)] * m
        data = build_data(A, terms, m, p, T, dvec)
        Q, P, Sstar, H, Qpow, Spow, Hpow, N0, Num, delta = data
        sec_sum = sigma_via_sections(A, terms, m, p, T, dvec, data=data)
        vals, zeros, _c, _D = ict.eval_grid(terms, m, A, T, p)
        brute_sum = (B ** m - zeros) % p
        ok = (sec_sum == brute_sum)
        Dstate = math.prod(delta)
        box = math.prod((p - 1) * delta[i] + 1 for i in range(m))
        vecs = one_step_sections(Num, p, delta, m)
        nonzero = sum(1 for v in vecs if any(v))
        unique = len({tuple(v) for v in vecs})
        rk1 = rank_mod(vecs, Dstate, p)
        orbit = "-"
        if do_orbit:
            exp_list = list(itertools.product(*[range(delta[i]) for i in range(m)]))
            seed = [N0.get(e, 0) for e in exp_list]
            orbit = str(reachable_span(seed, Hpow, delta, m, p))
        print(f"  m={m} p={p:2d} B={B} {typ:9s} A={A} | delta={delta} Dstate={Dstate} "
              f"sections={p**m} nz={nonzero} uniq={unique} rank1={rk1} orbit={orbit} | "
              f"box={box} Hpow_terms={len(Hpow)} | sec_sum={sec_sum} brute={brute_sum} "
              f"zeros={zeros} ok={ok}")

    # Verify S^*(z)^(p-1)=S^*(z^p)/S^*(z) polynomial identity on a tiny case
    terms = get_terms(2, 1, 1, 7)
    dvec = [2, 2]
    Sstar = s_star_terms(terms, 2, 7, 1, dvec)
    Spow = pow_star_pminus1(Sstar, 7, dvec)
    lhs = mul_dicts(Sstar, Spow, 7)
    rhs = {tuple(7 * x for x in e): c for e, c in Sstar.items()}
    print(f"  Polynomial identity S^*(z)*S^*(z)^(p-1)=S^*(z^p) verified "
          f"(p=7,m=2,T=1): {lhs == rhs} ({len(lhs)} terms)")

    # ------------------------------------------------------------------
    # C. Sign-halving / multivariate Bostan-Mori degree growth check
    # ------------------------------------------------------------------
    terms = get_terms(2, 1, 1, 5)
    dvec = [2, 2]
    data = build_data([1], terms, 2, 5, 1, dvec)
    H = data[3]
    deg_before = [max(e[i] for e in H) for i in range(2)]

    def sign_flip(P, signs, m, p):
        out = {}
        for e, c in P.items():
            cc = c
            for i in range(m):
                if signs[i] == -1 and (e[i] & 1):
                    cc = (-cc) % p
            if cc:
                out[e] = cc
        return out

    Heven = {(0, 0): 1}
    for s1 in (1, -1):
        for s2 in (1, -1):
            Heven = mul_dicts(Heven, sign_flip(H, (s1, s2), 2, 5), 5)
    all_even = all((e[0] % 2 == 0 and e[1] % 2 == 0) for e in Heven)
    Hw = {(e[0] // 2, e[1] // 2): c for e, c in Heven.items()}
    deg_after = [max(e[i] for e in Hw) for i in range(2)]
    print(f"\nC. m=2 sign-halving denominator check (p=5,B=1): deg_i(H)={deg_before}, "
          f"all exponents even={all_even}, deg_i(H_even in w_i=z_i^2)={deg_after} "
          f"(expected 2*deg_i for m=2)")

    print(f"\nTotal toy runtime: {time.perf_counter() - START:.2f} s")
    print("No ECDLP algorithm, preprocessing/query tradeoff, or O(n^(1/3)) claim is made.")


if __name__ == "__main__":
    main()
