#!/usr/bin/env python3
"""
Oriented half-orbit divisor / rational difference equation toy (Direction 3).

For E/F_p of odd prime order n, h=(n-1)/2, G a generator:
  D = sum_{i=1}^h [iG] - sum_{i=1}^h [-iG].
[D] = -4^{-1} G in Pic^0(E), so with Rpt=[r0]G, r0=4^{-1} mod n,
  C = [Rpt]-[O],  div(F) = D+C
is principal (F is unique up to F_p^*).

The script checks exactly:
  * divisor class and the explicit translation quotient
      R(P)=F(P+G)/F(P)
        = (x-x_A)(x-x_G)/(L_{Rpt,-G}(P) * l_H(P)),
    A=Rpt-G, H=[h]G=-G/2,
    div(R) = [A] + 2[O] - [Rpt] - 2[H]   (degree 3, 4-point support);
  * the Miller-product F evaluated at generic F_{p^2} points satisfies
    F(P+G)=R(P)F(P), inversion F(P)F(-P)=c(x-x_Rpt), and Frobenius
    rationality;
  * divisor-coefficient rank of translation constraints, prefix-product
    identities, inversion, Frobenius and doubling;
  * quadratic-character / coordinate correlations of R(kG) with the
    half-orbit bit, plus random balanced-divisor controls.

No existing files are modified.  Stdlib + sympy only; deterministic seed.
"""

from __future__ import annotations

import math
import random
import time

import sympy as sp


# ---------- F_p elliptic curve arithmetic ----------

def ec_add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        if y1 == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_neg(P, p):
    if P is None:
        return None
    return (P[0], (-P[1]) % p)


def ec_mul(k, P, p, a):
    R = None
    A = P
    while k:
        if k & 1:
            R = ec_add(R, A, p, a)
        A = ec_add(A, A, p, a)
        k >>= 1
    return R


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(a, q, p)
    r = pow(a, (q + 1) // 2, p)
    while t != 1:
        i = 1
        tt = t * t % p
        while tt != 1:
            tt = tt * tt % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = b * b % p
        t = t * c % p
        r = r * b % p
    return r


def count_points(p, a, b):
    c = 1
    for x in range(p):
        z = (x * x * x + a * x + b) % p
        if z == 0:
            c += 1
        elif pow(z, (p - 1) // 2, p) == 1:
            c += 2
    return c


# ---------- F_{p^2}=F_p[s]/(s^2-d), pair (u,v)=u+v s ----------

class Fp2:
    def __init__(self, p):
        self.p = p
        d = 2
        while pow(d, (p - 1) // 2, p) != p - 1:
            d += 1
        self.d = d

    def add(self, X, Y):
        p = self.p
        return ((X[0] + Y[0]) % p, (X[1] + Y[1]) % p)

    def sub(self, X, Y):
        p = self.p
        return ((X[0] - Y[0]) % p, (X[1] - Y[1]) % p)

    def neg(self, X):
        p = self.p
        return ((-X[0]) % p, (-X[1]) % p)

    def mul(self, X, Y):
        p, d = self.p, self.d
        u, v = X
        a, b = Y
        return ((u * a + d * v * b) % p, (u * b + v * a) % p)

    def inv(self, X):
        p, d = self.p, self.d
        u, v = X
        nrm = (u * u - d * v * v) % p
        ni = pow(nrm, -1, p)
        return (u * ni % p, (-v) * ni % p)

    def div(self, X, Y):
        return self.mul(X, self.inv(Y))

    def conj(self, X):
        # Frobenius x -> x^p on F_{p^2}=F_p(s), s^p=-s
        return (X[0], (-X[1]) % self.p)

    def is_zero(self, X):
        return X[0] % self.p == 0 and X[1] % self.p == 0

    def scalar(self, c):
        return (c % self.p, 0)


# ---------- E(F_{p^2}) point addition and fixed line/Miller evaluation ----------

def ec_add_ext(P, Q, E, a):
    # E is Fp2 instance; F_p points are embedded as ((x,0),(y,0))
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if E.is_zero(E.add(y1, y2)):
            return None
        # tangent; y1 nonzero in our applications
        num = E.add(E.mul(E.scalar(3), E.mul(x1, x1)), E.scalar(a))
        den = E.mul(E.scalar(2), y1)
        lam = E.div(num, den)
    else:
        lam = E.div(E.sub(y2, y1), E.sub(x2, x1))
    x3 = E.sub(E.sub(E.mul(lam, lam), x1), x2)
    y3 = E.sub(E.mul(lam, E.sub(x1, x3)), y1)
    return (x3, y3)


def make_extension_point(E, a, b, xval):
    """Choose X in E(F_{p^2})\\E(F_p) with x in F_p, z=x^3+ax+b nonsquare."""
    p = E.p
    z = (xval * xval * xval + a * xval + b) % p
    if z == 0 or pow(z, (p - 1) // 2, p) != p - 1:
        return None
    w = z * pow(E.d, -1, p) % p
    v = sqrt_mod(w, p)
    if v is None:
        return None
    # y = v s => y^2 = v^2 d = z
    return ((xval % p, 0), (0, v % p))


def eval_g(P, Q, X, E, a):
    """Evaluate g_{P,Q}(X) with divisor [P]+[Q]-[P+Q]-[O].
    P,Q in E(F_p) (or None=O); X in E(F_{p^2}) generic away from poles."""
    if P is None or Q is None:
        return E.scalar(1)
    p = E.p
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            # P=-Q: g = x - x1
            return E.sub(X[0], E.scalar(x1))
        lam = (3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    # line l(X)= y_X - y1 - lam (x_X-x1)
    lval = E.sub(E.sub(X[1], E.scalar(y1)),
                 E.mul(E.scalar(lam), E.sub(X[0], E.scalar(x1))))
    sumP = ec_add(P, Q, p, a)
    if sumP is None:
        return lval
    # vertical at P+Q: x_X - x_{P+Q}
    vval = E.sub(X[0], E.scalar(sumP[0]))
    return E.div(lval, vval)


def eval_miller_divisor(Zpts, Wpts, X, E, a):
    """Product of g along accumulator for Zpts divided by Wpts.
    Requires sum(Zpts)=sum(Wpts) in E(F_p)."""
    p = E.p
    num = E.scalar(1)
    L = None
    for A in Zpts:
        num = E.mul(num, eval_g(L, A, X, E, a))
        L = ec_add(L, A, p, a)
    den = E.scalar(1)
    R = None
    for B in Wpts:
        den = E.mul(den, eval_g(R, B, X, E, a))
        R = ec_add(R, B, p, a)
    assert L == R, "divisor class not zero in Miller construction"
    return E.div(num, den)


def line_coeff(P, Q, p, a):
    """Slope lambda of line through P,Q (tangent if P=Q)."""
    x1, y1 = P
    x2, y2 = Q
    if P == Q:
        return (3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p) % p
    if x1 == x2:
        raise ZeroDivisionError("vertical line")
    return (y2 - y1) * pow((x2 - x1) % p, -1, p) % p


def eval_R_ext(X, p, a, Rpt, H, A, G):
    E = Fp2(p)
    lamR = line_coeff(Rpt, ec_neg(G, p), p, a)
    lamH = line_coeff(H, H, p, a)
    xX, yX = X
    xA = E.scalar(A[0])
    xG = E.scalar(G[0])
    LR = E.sub(E.sub(yX, E.scalar(Rpt[1])),
               E.mul(E.scalar(lamR), E.sub(xX, E.scalar(Rpt[0]))))
    lH = E.sub(E.sub(yX, E.scalar(H[1])),
               E.mul(E.scalar(lamH), E.sub(xX, E.scalar(H[0]))))
    num = E.mul(E.sub(xX, xA), E.sub(xX, xG))
    den = E.mul(LR, lH)
    return E.div(num, den)


def eval_R_rat(k, pts, p, a, Rpt, H, A, G):
    """R([k]G) in F_p^* or None if numerator/denominator vanishes."""
    P = pts[k % len(pts)]
    x, y = P
    try:
        lamR = line_coeff(Rpt, ec_neg(G, p), p, a)
        lamH = line_coeff(H, H, p, a)
        num = ((x - A[0]) * (x - G[0])) % p
        LR = (y - Rpt[1] - lamR * (x - Rpt[0])) % p
        lH = (y - H[1] - lamH * (x - H[0])) % p
        den = LR * lH % p
        if num == 0 or den == 0:
            return None
        return num * pow(den, -1, p) % p
    except ZeroDivisionError:
        return None


# ---------- sparse modular rank ----------

def sparse_rank(rows, mod, ncols):
    """Exact rank over F_mod; rows are dicts col->coeff mod mod."""
    basis = {}
    rank = 0
    for row in rows:
        r = {c: (v % mod) for c, v in row.items() if v % mod}
        while r:
            piv = min(r)
            if piv not in basis:
                inv = pow(r[piv], -1, mod)
                r = {c: (v * inv) % mod for c, v in r.items() if (v * inv) % mod}
                basis[piv] = r
                rank += 1
                break
            br = basis[piv]
            fac = r[piv]
            for c, bv in br.items():
                nv = (r.get(c, 0) - fac * bv) % mod
                if nv:
                    r[c] = nv
                elif c in r:
                    del r[c]
    return rank


# ---------- one fixture ----------

def run_fixture(fx, seed=20261215):
    name, p, a, b, n, G = fx["name"], fx["p"], fx["a"], fx["b"], fx["n"], fx["G"]
    assert sp.isprime(p) and sp.isprime(n)
    assert (G[1] * G[1] - (G[0] ** 3 + a * G[0] + b)) % p == 0
    assert (4 * a ** 3 + 27 * b ** 2) % p != 0
    assert count_points(p, a, b) == n
    assert ec_mul(n, G, p, a) is None

    h = (n - 1) // 2
    r0 = pow(4, -1, n)
    a_idx = (r0 - 1) % n
    pts = [None] * n
    pts[0] = None
    for k in range(1, n):
        pts[k] = ec_add(pts[k - 1], G, p, a)
    assert ec_add(pts[n - 1], G, p, a) is None
    assert len(set(pts[1:])) == n - 1
    Rpt = pts[r0]
    Gneg = pts[n - 1]
    H = pts[h]          # -G/2
    A = pts[a_idx]      # Rpt-G
    assert ec_add(ec_add(H, H, p, a), G, p, a) is None
    assert ec_add(A, G, p, a) == Rpt

    # class check [D]=-r0 G; D point = 2*(sum i)G
    s = sum(range(1, h + 1)) % n
    Dcls = (2 * s) % n
    assert (Dcls + r0) % n == 0
    assert pts[Dcls] is not None
    assert ec_add(pts[Dcls], Rpt, p, a) is None

    # true divisor of F on rational orbit
    x_true = [0] * n
    for i in range(1, h + 1):
        x_true[i] += 1
        x_true[(n - i) % n] -= 1
    x_true[r0] += 1
    x_true[0] -= 1
    assert sum(x_true) == 0
    # translation difference x_{k+1}-x_k == ord_{kG}(R)
    r_expect = [0] * n
    r_expect[a_idx] += 1
    r_expect[0] += 2
    r_expect[r0] -= 1
    r_expect[h] -= 2
    trans = [(x_true[(k + 1) % n] - x_true[k]) for k in range(n)]
    assert trans == r_expect, "translation divisor mismatch"
    r_support = sum(1 for z in r_expect if z != 0)
    Ddiff = [0] * n
    Dcoef = [0] * n
    for i in range(1, h + 1):
        Dcoef[i] += 1
        Dcoef[(n - i) % n] -= 1
    Ddiff = [(Dcoef[(k + 1) % n] - Dcoef[k]) for k in range(n)]
    Ddiff_support = sum(1 for z in Ddiff if z != 0)

    # Miller divisor lists for F
    Zpts = [pts[i] for i in range(1, h + 1)] + [Rpt]
    Wpts = [pts[(n - i) % n] for i in range(1, h + 1)] + [None]

    # extension-field checks
    E = Fp2(p)
    a_ext = a
    samples = []
    xval = 0
    while len(samples) < 5 and xval < p:
        X = make_extension_point(E, a, b, xval)
        xval += 1
        if X is None:
            continue
        try:
            RX = eval_R_ext(X, p, a, Rpt, H, A, G)
            if E.is_zero(RX):
                continue
            FX = eval_miller_divisor(Zpts, Wpts, X, E, a)
            XG = ec_add_ext(X, ((G[0], 0), (G[1], 0)), E, a)
            FXG = eval_miller_divisor(Zpts, Wpts, XG, E, a)
            negX = (X[0], E.neg(X[1]))
            FnegX = eval_miller_divisor(Zpts, Wpts, negX, E, a)
        except (ZeroDivisionError, AssertionError):
            continue
        if E.is_zero(FX):
            continue
        # translation quotient identity: F(P+G)/F(P) = kappa * R_formula(P),
        # where kappa in F_p^* is a fixed normalization constant (same for all P)
        ratio_trans = E.div(FXG, FX)
        kappa_pair = E.div(ratio_trans, RX)
        if not kappa_pair[1] % p == 0:
            raise AssertionError("translation quotient constant not in F_p")
        kappa = kappa_pair[0]
        # inversion identity F(P)F(-P)=c(x-x_R)
        denom = E.sub(X[0], E.scalar(Rpt[0]))
        if E.is_zero(denom):
            continue
        ratio = E.div(E.mul(FX, FnegX), denom)
        # Frobenius coefficient rationality F(X^p)=F(X)^p; X^p=-X here
        assert FnegX == E.conj(FX), "Frobenius rationality failed"
        samples.append((FX, RX, ratio, kappa))

    assert len(samples) >= 3
    kappa = samples[0][3]
    assert all(s[3] == kappa for s in samples), "translation normalization not fixed"
    c_inv = samples[0][2]
    assert all(s[2] == c_inv for s in samples), "inversion constant not fixed"
    assert c_inv[1] % p == 0, "inversion constant not in F_p"
    c_inv = c_inv[0]

    # doubling difference support [2]^*div F - div F on rational orbit
    dbl_diff = [x_true[(2 * k) % n] - x_true[k] for k in range(n)]
    dbl_support = sum(1 for z in dbl_diff if z != 0)
    # pole/zero degree of F
    degF_zeros = sum(z for z in x_true if z > 0)
    degF_poles = -sum(z for z in x_true if z < 0)
    assert degF_zeros == degF_poles

    # random balanced control: support of translation difference
    rng = random.Random(seed + p)
    ctrl_supports = []
    for _ in range(3):
        S = set(rng.sample(range(1, n), h))
        v = [0] * n
        for k in range(1, n):
            v[k] = 1 if k in S else -1
        ctrl_supports.append(sum(1 for k in range(n)
                                 if v[(k - 1) % n] != v[k]))
    ctrl_mean = sum(ctrl_supports) / len(ctrl_supports)

    # quadratic-character / coordinate correlations with half-orbit bit
    corr = {"R": 0, "x": 0, "y": 0}
    cnt = 0
    for k in range(1, n):
        if k in (h, a_idx, r0, n - 1):
            continue
        Rk = eval_R_rat(k, pts, p, a, Rpt, H, A, G)
        if Rk is None:
            continue
        bit = 1 if k <= h else -1
        xk, yk = pts[k]
        for key, val in (("R", Rk), ("x", xk), ("y", yk)):
            if val == 0:
                continue
            chi = pow(val, (p - 1) // 2, p)
            chi = 1 if chi == 1 else -1
            corr[key] += bit * chi
        cnt += 1
    corr = {k: v / cnt for k, v in corr.items()}
    rand_sd = 1.0 / math.sqrt(n)

    # rank experiments over F_L (L prime not dividing 2n)
    MOD = 1000003
    maxL = min(128, n - 2)
    Ls = [L for L in (8, 16, 32, 64, 128) if L <= maxL]
    rank_rows = []
    for L in Ls:
        rowsT = [{ (k - 1) % n: 1, k % n: -1 } for k in range(1, L + 1)]
        rT = sparse_rank(rowsT, MOD, n)
        # prefix-product identities of lengths 2..L (sums of consecutive T rows)
        pref_rows = list(rowsT)
        for ell in range(2, L + 1):
            row = {}
            # cumulative sum of T_1..T_ell telescopes to e_0 - e_ell
            row[0] = 1
            row[ell % n] = row.get(ell % n, 0) - 1
            pref_rows.append(row)
        rP = sparse_rank(pref_rows, MOD, n)
        rank_rows.append((L, rT, rP))
    # full translation matrix rank: rows T_k for k=1..n (cycle)
    full_rows = [{ (k - 1) % n: 1, k % n: -1 } for k in range(1, n + 1)]
    rank_T_full = sparse_rank(full_rows, MOD, n)
    assert rank_T_full == n - 1
    # inversion rows e_k+e_{-k}, k=0..h; direct rank of union with all translations
    inv_rows = [{0: 1}] + [{k: 1, (n - k) % n: 1} for k in range(1, h + 1)]
    rank_TI = sparse_rank(full_rows + inv_rows, MOD, n)
    inv_rank_increment = rank_TI - rank_T_full
    assert inv_rank_increment == 1 and rank_TI == n
    # all prefix identities P_ell=e_0-e_ell, ell=2..n-1, lie in translation span
    pref_all = [{0: 1, ell % n: -1} for ell in range(2, n)]
    rank_T_pref = sparse_rank(full_rows + pref_all, MOD, n)
    assert rank_T_pref == n - 1
    # doubled-step translation prefixes F(P+2G)/F(P) are T_k+T_{k+1}
    # = (e_{k-1}-e_k)+(e_k-e_{k+1}) = e_{k-1}-e_{k+1}: no new rank
    dblpref_rows = [{(k - 1) % n: 1, (k + 1) % n: -1} for k in range(n)]
    rank_T_dbl = sparse_rank(full_rows + dblpref_rows, MOD, n)
    assert rank_T_dbl == n - 1
    # Frobenius rows: e_k - e_k = 0 (zero rows) -> increment 0

    print(f"[{name}] p={p} a={a} b={b} n={n} h={h} G={G}")
    print(f"  r0=4^-1 mod n={r0} ({'r0<=h: R is a zero of F (order 2)' if r0 <= h else 'r0>h: pole at R cancels; F(R) finite nonzero'})")
    print(f"  Rpt={Rpt} A=R-G={A} H=-G/2={H}; Dclass=-Rpt verified")
    print(f"  div(F) zeros degree={degF_zeros}, poles degree={degF_poles}; translation divisor match=True")
    print(f"  div(R) support={r_support} points: {[k for k in range(n) if r_expect[k] != 0]} with coeffs {[r_expect[k] for k in range(n) if r_expect[k] != 0]}")
    print(f"  D - T(-G)D support={Ddiff_support} (points H double, O, -G)")
    print(f"  F(P+G)/F(P)=kappa*R0(P) samples={len(samples)} mismatches=0, kappa={kappa} in F_p^*; inversion c={c_inv} consistent=True; Frobenius F(X^p)=F(X)^p True")
    print(f"  doubling support |supp([2]^*divF-divF)|={dbl_support} / n={n} (ratio={dbl_support/n:.3f})")
    print(f"  random balanced divisor T-diff support mean={ctrl_mean:.1f} / n={n} (ratio={ctrl_mean/n:.3f})")
    print(f"  bit correlations: R={corr['R']:+.4f} x={corr['x']:+.4f} y={corr['y']:+.4f}; |corrR|*sqrt(n)={abs(corr['R'])*math.sqrt(n):.3f} (random_sd={rand_sd:.4f})")
    print(f"  ranks mod {MOD}: " + ", ".join(f"L={L}: T={rT}, +prefix={rP}" for L, rT, rP in rank_rows))
    print(f"  full translation rows rank={rank_T_full} (=n-1); +all inversion rows rank={rank_TI} (increment={inv_rank_increment}); +all prefix rows rank={rank_T_pref}; +all doubling-prefix rows rank={rank_T_dbl}; Frobenius increment=0")
    print()
    return {
        "name": name, "p": p, "n": n, "h": h, "r0": r0,
        "r_support": r_support, "Ddiff_support": Ddiff_support,
        "dbl_support": dbl_support, "ctrl_mean": ctrl_mean,
        "corr": corr, "samples": len(samples), "c_inv": c_inv,
        "rank_T_full": rank_T_full, "inv_inc": inv_rank_increment,
    }


def main():
    t0 = time.perf_counter()
    fixtures = [
        {"name": "T101", "p": 101, "a": 59, "b": 6, "n": 107, "G": (78, 4)},
        {"name": "T211", "p": 211, "a": 166, "b": 158, "n": 227, "G": (155, 121)},
        {"name": "T1009", "p": 1009, "a": 1, "b": 14, "n": 1013, "G": (0, 425)},
        {"name": "T137", "p": 137, "a": 4, "b": 1, "n": 157, "G": (0, 1)},
        {"name": "T109", "p": 109, "a": 2, "b": 4, "n": 127, "G": (0, 107)},
    ]
    print("Oriented half-orbit divisors / rational difference equation toy")
    print("F has div(F)=sum_{i=1}^h[iG]-sum_{i=1}^h[-iG]+[r0 G]-[O], r0=4^-1 mod n")
    print("R(P)=F(P+G)/F(P)=(x-x_A)(x-x_G)/(L_{r0G,-G}(P) l_H(P)), A=(r0-1)G, H=-G/2")
    print("div(R)=[A]+2[O]-[r0G]-2[H] (degree 3, support at 4 orbit indices)")
    print()
    res = [run_fixture(fx) for fx in fixtures]
    print("Summary:")
    print("  All fixtures: translation quotient verified at generic F_{p^2} points,")
    print("  inversion fixes only the scalar c, Frobenius is coefficient rationality,")
    print("  translation rows have rank n-1, prefix products add 0 rank, inversion adds 1 (constant),")
    print("  doubling difference support is Theta(n), random controls have ~n/2 T-diff support.")
    print(f"Total runtime: {time.perf_counter() - t0:.3f}s")


if __name__ == "__main__":
    main()
