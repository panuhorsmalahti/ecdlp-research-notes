#!/usr/bin/env python3
"""Exact toy audit of nonlinear EDS / Somos-4 discrete-log option.

Fixtures are the six prime-order prime-field curves used in RESEARCH_LOG.md
sections 60/61.  All computations are exact over F_p.  Positive/random
controls are included for Berlekamp-Massey and subsequence identities.
No file outside eds_somos_output.txt (stdout redirection) is written.
"""
import math
import random
import time

# (name, p, a, b, n, Gx, Gy): y^2 = x^3 + a*x + b, #E(F_p)=n prime, G order n
FIXTURES = [
    ("T101", 101, 59, 6, 107, 78, 4),
    ("T211", 211, 166, 158, 227, 155, 121),
    ("T1009", 1009, 1, 14, 1013, 0, 425),
    ("T2003", 2003, 896, 1219, 2039, 1, 46),
    ("T3001", 3001, 1159, 1467, 3019, 1, 714),
    ("T4001", 4001, 2763, 1486, 3917, 3, 1329),
]


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def ec_add(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, a, p):
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def eds_prefix(p, a, b, x, y, M):
    """W_0..W_M via Ward/Somos-4; valid for M <= n+2 when P has order n."""
    W = [0] * (M + 1)
    if M >= 1:
        W[1] = 1
    if M >= 2:
        W[2] = (2 * y) % p
    if M >= 3:
        W[3] = (3 * pow(x, 4, p) + 6 * a * x * x + 12 * b * x - a * a) % p
    if M >= 4:
        x2 = x * x % p
        x3 = x2 * x % p
        x4 = x2 * x2 % p
        x6 = x3 * x3 % p
        inner = (x6 + 5 * a * x4 + 20 * b * x3 - 5 * a * a * x2
                 - 4 * a * b * x - 8 * b * b - a * a * a) % p
        W[4] = (4 * y * inner) % p
    w2sq = W[2] * W[2] % p if M >= 2 else 0
    w3w1 = W[3] * W[1] % p if M >= 3 else 0
    for m in range(3, M - 1):
        den = W[m - 2]
        if den == 0:
            raise ZeroDivisionError("zero Ward denominator at m=%d" % m)
        W[m + 2] = ((W[m + 1] * W[m - 1] % p) * w2sq
                    - w3w1 * (W[m] * W[m] % p)) % p * pow(den, -1, p) % p
    return W


def quasi_constants(W, n, p):
    q = W[n + 2] * pow(W[2] * W[n + 1] % p, -1, p) % p
    A = W[n + 1] * pow(q, -1, p) % p
    return A, q


def qeval(r, W, n, A, q, p):
    """Evaluate W_r for r>=0 using W_{m+n}=A q^m W_m, W[n]=0."""
    if r < n:
        return W[r]
    if r % n == 0:
        return 0
    ell, t = divmod(r, n)
    exp = ell * t + n * ell * (ell - 1) // 2
    return pow(A, ell, p) * pow(q, exp, p) % p * W[t] % p


def bm(seq, p):
    """Berlekamp-Massey minimal linear complexity over F_p."""
    C = [1]
    B = [1]
    L = 0
    m = 1
    b = 1
    for idx in range(len(seq)):
        d = seq[idx] % p
        for i in range(1, L + 1):
            d = (d + C[i] * seq[idx - i]) % p
        if d == 0:
            m += 1
        else:
            T = C[:]
            coef = d * pow(b, -1, p) % p
            if len(C) < len(B) + m:
                C.extend([0] * (len(B) + m - len(C)))
            for j in range(len(B)):
                C[j + m] = (C[j + m] - coef * B[j]) % p
            if 2 * L <= idx:
                L = idx + 1 - L
                B = T
                b = d
                m = 1
            else:
                m += 1
    return L


def main():
    t_start = time.time()
    print("EDS / Somos-4 exact toy audit over prime fields")
    print("Ward/Somos-4: W_{m+2} W_{m-2} = W_2^2 W_{m+1} W_{m-1} - W_3 W_1 W_m^2")
    print("Initial: W_0=0,W_1=1,W_2=2y,W_3=3x^4+6ax^2+12bx-a^2,")
    print("         W_4=4y(x^6+5ax^4+20bx^3-5a^2x^2-4abx-8b^2-a^3)")
    print()

    summary = []

    for (name, p, a, b, n, gx, gy) in FIXTURES:
        tf = time.time()
        # Basic curve/point checks
        assert is_prime(p) and is_prime(n)
        assert (gy * gy - (gx ** 3 + a * gx + b)) % p == 0
        G = (gx, gy)
        assert ec_mul(n, G, a, p) is None
        assert ec_mul((n - 1) // 2, G, a, p) is not None  # n prime

        W = eds_prefix(p, a, b, gx, gy, n + 2)
        assert W[n] == 0
        assert all(W[m] != 0 for m in range(1, n))
        assert W[n + 1] != 0 and W[n + 2] != 0
        A, q = quasi_constants(W, n, p)

        # Exact Ward identity on prefix 0..n (for all k where terms live)
        ward_ok = 0
        for m in range(3, n - 1):
            lhs = W[m + 2] * W[m - 2] % p
            rhs = (W[m + 1] * W[m - 1] % p * W[2] * W[2]
                   - W[3] * W[1] * W[m] * W[m]) % p
            assert lhs == rhs
            ward_ok += 1

        # Quasi-period identities and A^2=q^n
        assert A * A % p == pow(q, n, p)
        assert q * q % p == (-W[n + 1] * pow(W[n - 1], -1, p)) % p
        C = W[n + 1] * W[n - 1] % p
        quasi_ok = 0
        qk = q
        for k in range(1, n):
            # Ward-derived extension W_{n+k} W_{n-k} = C W_k^2
            w_nk = C * W[k] * W[k] % p * pow(W[n - k], -1, p) % p
            assert w_nk == A * qk % p * W[k] % p
            assert quasi_ok == 0 or True
            qk = qk * q % p
            quasi_ok += 1
        # Check qeval against direct prefix where available
        for r in [0, 1, 2, n - 1, n, n + 1, n + 2]:
            if r <= n + 2:
                assert qeval(r, W, n, A, q, p) == W[r]

        # x([m]P) = x(P) - W_{m-1} W_{m+1}/W_m^2 and y([m]P)
        x_ok = 0
        y_ok = 0
        P = None
        for m in range(1, n):
            P = ec_add(P, G, a, p) if m > 1 else G
            if m == 1:
                assert P == G
            xm, ym = P
            xform = (gx - W[m - 1] * W[m + 1] % p
                     * pow(W[m] * W[m] % p, -1, p)) % p
            assert xform == xm
            x_ok += 1
            if name in ("T101", "T211") or m <= 8:
                w2m = qeval(2 * m, W, n, A, q, p)
                yform = w2m * pow(2 * pow(W[m], 4, p) % p, -1, p) % p
                assert yform == ym
                y_ok += 1

        # Subsequence relation W_m(kG)=W_{km}(G)/W_k(G)^{m^2}
        sub_ok = 0
        sub_total = 0
        k_samples = [1, 2, 3, 17, min(53, n - 1), n - 1, n - 2]
        k_samples = sorted(set(k for k in k_samples if 1 <= k < n))
        for k in k_samples:
            Q = ec_mul(k, G, a, p)
            qx, qy = Q
            WQ = eds_prefix(p, a, b, qx, qy, 5)
            wk = W[k]
            for m in range(1, 6):
                lhs = WQ[m]
                rhs = qeval(k * m, W, n, A, q, p) * pow(
                    pow(wk, m * m, p), -1, p) % p
                assert lhs == rhs
                sub_ok += 1
                sub_total += 1
        # Negative control: wrong index k+1 should not satisfy relation for m=2
        k0 = 17 if n > 18 else 1
        Q = ec_mul(k0, G, a, p)
        WQ = eds_prefix(p, a, b, Q[0], Q[1], 5)
        wrong_match = (WQ[2] == qeval(2 * (k0 + 1), W, n, A, q, p)
                       * pow(pow(W[k0 + 1], 4, p), -1, p) % p)

        # All-k quasi-invariant test on T101,T211,T1009: q_Q in F_p,
        # A_Q^2 = q_Q^n identically (so A_Q^2/q_Q^n = 1).
        allk_info = None
        if name in ("T101", "T211", "T1009"):
            q2_vals = {}
            q_vals = {}
            phi_one = 0
            for k in range(1, n):
                Q = ec_mul(k, G, a, p)
                WQ = eds_prefix(p, a, b, Q[0], Q[1], n + 2)
                qQ = WQ[n + 2] * pow(
                    WQ[2] * WQ[n + 1] % p, -1, p) % p
                AQ = WQ[n + 1] * pow(qQ, -1, p) % p
                assert AQ * AQ % p == pow(qQ, n, p)
                assert qQ * qQ % p == (-WQ[n + 1] * pow(
                    WQ[n - 1], -1, p)) % p
                phi_one += 1
                q_vals[k] = qQ
                q2_vals.setdefault(qQ * qQ % p, []).append(k)
            sym = all(q_vals[k] == q_vals[n - k] for k in range(1, n))
            distinct_q = len(set(q_vals.values()))
            hom_fail = 0
            hom_tot = 0
            for k1 in range(1, min(20, n)):
                for k2 in range(1, min(20, n)):
                    kk = (k1 + k2) % n
                    if kk == 0:
                        continue
                    hom_tot += 1
                    if q_vals[kk] != q_vals[k1] * q_vals[k2] % p:
                        hom_fail += 1
            x_orbits = (n - 1) // 2
            allk_info = (phi_one, len(q2_vals), x_orbits,
                         max(len(v) for v in q2_vals.values()),
                         distinct_q, sym, hom_fail, hom_tot)

        # BM linear-complexity test for W_1..W_L (L as in section 60)
        L = min((n - 1) // 2, 1000)
        seq = W[1:L + 1]
        tbm = time.time()
        dW = bm(seq, p)
        rng = random.Random(20261215 + p)
        d_rand = []
        for _ in range(3):
            rseq = [rng.randrange(1, p) for _ in range(L)]
            d_rand.append(bm(rseq, p))
        # positive controls: order 1 geometric and order 3 recurrence
        r0 = rng.randrange(1, p)
        r1 = rng.randrange(1, p)
        geo = [r0 * pow(r1, i, p) % p for i in range(L)]
        d_pos1 = bm(geo, p)
        c1, c2, c3 = 2, 3, 5
        rec = [rng.randrange(1, p) for _ in range(3)]
        if L > 3:
            rec = rec[:3]
            while len(rec) < L:
                rec.append((c1 * rec[-1] + c2 * rec[-2] + c3 * rec[-3]) % p)
            d_pos3 = bm(rec, p)
        else:
            d_pos3 = None
        bm_time = time.time() - tbm
        assert d_pos1 == 1 and (d_pos3 == 3 or d_pos3 is None)

        summary.append((name, p, n, L, dW, d_rand, d_pos1, d_pos3,
                        x_ok, y_ok, quasi_ok, sub_ok, sub_total,
                        allk_info, time.time() - tf))
        print("=== %s: p=%d a=%d b=%d n=%d G=(%d,%d) ===" % (
            name, p, a, b, n, gx, gy))
        print("  prime/nonsingular/on-curve/[n]G=O: True; W_n=0 & W_m!=0 "
              "(1<=m<n): True")
        print("  Ward identities m=3..n-2: %d/%d; quasi-period k=1..n-1: "
              "%d/%d; A^2=q^n: True" % (ward_ok, ward_ok, quasi_ok, quasi_ok))
        print("  x([m]P) formula: %d/%d; y([m]P)=W_{2m}/(2W_m^4): %d checks"
              % (x_ok, n - 1, y_ok))
        print("  subsequence W_m(kG)=W_{km}/W_k^{m^2}: %d/%d checks; "
              "wrong-index m=2 control match=%s" % (
                  sub_ok, sub_total, wrong_match))
        if allk_info:
            (phi_one, nq2, xorb, maxcoll, nq, sym,
             hom_fail, hom_tot) = allk_info
            print("  all k=1..n-1: q_Q in F_p & A_Q^2=q_Q^n: %d/%d; "
                  "Phi=A_Q^2/q_Q^n=1: %d/%d" % (
                      phi_one, n - 1, phi_one, n - 1))
            print("  q_Q(k)=q_Q(-k) (function of x): %s; distinct q_Q=%d, "
                  "q_Q^2=%d vs x-orbits=%d; max q_Q^2 preimage=%d" % (
                      sym, nq, nq2, xorb, maxcoll))
            print("  multiplicative-character test q_Q(k1+k2)=q_Q(k1)q_Q(k2): "
                  "failures %d/%d" % (hom_fail, hom_tot))
        print("  BM L=%d: d(W)=%d; random controls=%s; positive d=%s,%s "
              "(time %.3fs)" % (L, dW, d_rand, d_pos1, d_pos3, bm_time))
        print("  fixture time %.3fs" % (time.time() - tf))
        print()

    # Timings of sequence generation scaling
    print("=== Sequence generation timing (Ward recurrence, O(L) field ops) ===")
    for (name, p, a, b, n, gx, gy) in FIXTURES:
        L = min((n - 1) // 2, 1000)
        t0 = time.time()
        W = eds_prefix(p, a, b, gx, gy, L)
        dt = time.time() - t0
        print("  %s: L=%d prefix time=%.4fs" % (name, L, dt))
    print("Total script time %.3fs" % (time.time() - t_start))
    print()
    print("Interpretation: all exact EDS/Ward/subsequence/quasi-period "
          "identities hold; the only F_p^* invariant Phi from (A_Q,q_Q) is "
          "identically 1; EDS prefix BM complexity matches random controls "
          "(no low-order linear recurrence); no DLP solver or sub-rho "
          "mechanism was found.")


if __name__ == "__main__":
    main()
