#!/usr/bin/env python3
"""
Single-frequency complex phase recovery: small-field diagnostics.

Question (Codex priority 2, ordinary prime-field ECDLP):
  For a public bounded feature F on E(F_p) (|<F>| <= 1) let
      mu_xi = (1/n) sum_{a=0}^{n-1} F([a]G) exp(-2*pi*i*xi*a/n).
  If some known frequency xi has |mu_xi| >= n^{-1/6-o(1)}, and mu_xi can be
  estimated to constant phase accuracy in about |mu_xi|^{-2} samples, then
  shifted means
      mu_xi(Q) = (1/n) sum_a F([a]G + Q) exp(-2*pi*i*xi*a/n)
               = exp(2*pi*i*xi*k/n) mu_xi,    Q = [k]G,
  together with O(log n) phase/unwrapping steps give a conditional
  soft-O(build + D + |mu|^{-2}) phase-estimation route to k.

This script is a DIAGNOSTIC ONLY.  It:
  * uses ten small prime-order ordinary prime-field curves (p=101..64007);
  * tests preregistered features F = exp(2*pi*i*f(P)/p) for f=x, y and
    four orbit-pole rational functions f = y*A(x)/H(x) with H =
    prod_{j=1}^M (x-x([j]G)), M=floor(n^{1/3}/2), pole degree D=2M+1,
    and nonuniform residues w_j in {j, j^2, 1, 1/j};
  * tests 16 random pole controls per fixture: 8 random residues on the
    same orbit poles, 8 random pole locations J (distinct j from the half
    orbit) with weights j;
  * builds numerator/denominator polynomials H,A over F_p and verifies the
    rational representation against the partial-fraction definition;
  * computes exact direct sums (and full FFT for the preregistered
    features) for all frequencies, reports |mu_1|, |mu_1|*sqrt(n)/D,
    frequency-0 values, all-frequency maxima, and compares with the
    Kohel-Shparlinski character-sum bound |S_H| <= 2*deg(f)*sqrt(p)
    (Theorem 1 / Corollary 1 of Kohel-Shparlinski, ANTS 2000) and with
    the random-phase baseline |mu| ~ 1/sqrt(n);
  * tests Monte-Carlo shifted-mean estimators, their RMSE, required sample
    counts, and phase-unwrapping/bit-recovery on synthetic phase noise and
    on a planted coherent feature.

No existing workspace file was modified.  No O(n^{1/3}) / ECDLP claim.
"""

from __future__ import annotations

import math
import random
import time
from collections import OrderedDict

import numpy as np
import sympy as sp

SEED = 20261215
TWO_PI = 2.0 * math.pi

# Existing workspace fixtures + four deterministic larger prime-order fixtures
# (generated offline by the same tiny search over random (a,b); verified here
# by direct point count and order check).
FIXTURES = [
    ("T101",  101,   59,    6,    107,   (78, 4)),
    ("T211",  211,   166,   158,  227,   (155, 121)),
    ("T1009", 1009,  1,     14,   1013,  (0, 425)),
    ("T2003", 2003,  896,   1219, 2039,  (1, 46)),
    ("T3001", 3001,  1159,  1467, 3019,  (1, 714)),
    ("T4001", 4001,  2763,  1486, 3917,  (3, 1329)),
    ("T8009", 8009,  5261,  6208, 7963,  (5320, 2450)),
    ("T16001", 16001, 14820, 1030, 16193, (8432, 280)),
    ("T32003", 32003, 12196, 23534, 31699, (27568, 21375)),
    ("T64007", 64007, 51914, 49057, 64153, (40094, 9109)),
]

N_RANDOM_WEIGHT_CONTROLS = 8
N_RANDOM_POLE_CONTROLS = 8


# ---------------------------------------------------------------------------
# Elliptic curve arithmetic (short Weierstrass y^2 = x^3 + a x + b mod p)
# ---------------------------------------------------------------------------
def ec_add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        lam = (3 * x1 * x1 + a) % p * pow((2 * y1) % p, p - 2, p) % p
    else:
        lam = (y2 - y1) % p * pow((x2 - x1) % p, p - 2, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def _ec_mul(k, P, p, a):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, p, a)
        Q = ec_add(Q, Q, p, a)
        k >>= 1
    return R


def point_count(p, a, b):
    s = 0
    for x in range(p):
        rhs = (x * x % p * x + a * x + b) % p
        if rhs == 0:
            s += 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            s += 2
    return s + 1


def build_orbit(p, a, G, n):
    """Return x[a],y[a] for P_a=[a]G, a=0..n-1; x[0]=y[0]=0 (O sentinel)."""
    xs = [0] * n
    ys = [0] * n
    P = G
    for k in range(1, n):
        xs[k], ys[k] = P
        P = ec_add(P, G, p, a)
    assert P is None, "G did not have order dividing n"
    return np.array(xs, dtype=np.int64), np.array(ys, dtype=np.int64)


# ---------------------------------------------------------------------------
# Polynomial helpers mod p (ascending coefficient lists)
# ---------------------------------------------------------------------------
def build_H(roots, p):
    H = [1]
    for r in roots:
        r %= p
        new = [0] * (len(H) + 1)
        for i, c in enumerate(H):
            new[i] = (new[i] - r * c) % p
            new[i + 1] = (new[i + 1] + c) % p
        H = new
    return H


def div_linear(poly, r, p):
    """Quotient of ascending poly by (x-r); asserts remainder zero."""
    r %= p
    desc = list(reversed(poly))
    q_desc = [desc[0] % p]
    for coeff in desc[1:-1]:
        q_desc.append((coeff + q_desc[-1] * r) % p)
    rem = (desc[-1] + q_desc[-1] * r) % p
    assert rem == 0
    return list(reversed(q_desc))


def build_A(H, roots, weights, p):
    M = len(roots)
    A = [0] * M
    for r, w in zip(roots, weights):
        q = div_linear(H, r, p)
        w %= p
        for i in range(M):
            A[i] = (A[i] + w * q[i]) % p
    return A


def eval_poly_np(poly, x_arr, p):
    val = np.zeros_like(x_arr, dtype=np.int64)
    for coeff in reversed(poly):
        val = (val * x_arr + coeff) % p
    return val


def eval_poly_scalar(poly, x, p):
    v = 0
    for coeff in reversed(poly):
        v = (v * x + coeff) % p
    return v


def batch_inverse_np(arr, p):
    """Elementwise inverse mod p, zero maps to zero.  O(n) field ops."""
    a = np.array(arr, dtype=np.int64, copy=True) % p
    zero_mask = (a == 0)
    a[zero_mask] = 1
    n = len(a)
    pref = [0] * n
    acc = 1
    for i in range(n):
        acc = (acc * int(a[i])) % p
        pref[i] = acc
    inv_acc = pow(acc, p - 2, p)
    inv = np.empty(n, dtype=np.int64)
    for i in range(n - 1, 0, -1):
        inv[i] = (inv_acc * pref[i - 1]) % p
        inv_acc = (inv_acc * int(a[i])) % p
    inv[0] = inv_acc
    inv[zero_mask] = 0
    return inv


# ---------------------------------------------------------------------------
# Feature construction
# ---------------------------------------------------------------------------
def phase_feature_from_fmod(f_mod, defined_mask, p):
    F = np.zeros(len(f_mod), dtype=np.complex128)
    F[defined_mask] = np.exp(1j * TWO_PI * (f_mod[defined_mask] % p) / p)
    return F


def orbit_pole_feature(x_arr, y_arr, roots, weights, p, H_poly=None,
                       invH=None, verify_samples=None):
    """F(P_a)=exp(2*pi*i*f(P_a)/p), f=y*sum_j w_j/(x-x_j), 0 at poles/O."""
    n = len(x_arr)
    H = build_H(roots, p) if H_poly is None else H_poly
    A = build_A(H, roots, weights, p)
    if invH is None:
        Hvals = eval_poly_np(H, x_arr, p)
        invH = batch_inverse_np(Hvals, p)
    Hvals = eval_poly_np(H, x_arr, p)
    Avals = eval_poly_np(A, x_arr, p)
    f_mod = (((y_arr * Avals) % p) * invH) % p
    mask = (Hvals != 0)
    mask[0] = False  # P_0=O: f has a simple pole at O (for H degree >=1)
    # Direct partial-fraction verification at selected points (exact mod p)
    if verify_samples is not None:
        bad = 0
        checked = 0
        for idx in verify_samples:
            if idx == 0 or Hvals[idx] == 0:
                continue
            xv = int(x_arr[idx]) % p
            yv = int(y_arr[idx]) % p
            s = 0
            for r, w in zip(roots, weights):
                s = (s + (w % p) * pow((xv - r) % p, p - 2, p)) % p
            direct = (yv * s) % p
            if direct != int(f_mod[idx]):
                bad += 1
            checked += 1
        assert bad == 0 and checked > 0
    F = phase_feature_from_fmod(f_mod, mask, p)
    return F, H, A, f_mod, mask, invH


def feature_from_mod_function(f_mod, defined_mask, p):
    return phase_feature_from_fmod(f_mod, defined_mask, p)


# ---------------------------------------------------------------------------
# Direct sums and DFT
# ---------------------------------------------------------------------------
def direct_mu(F, w, n):
    return complex(np.dot(F, w)) / n


def sums_for_feature(F, w0, w1):
    n = len(F)
    mu0 = direct_mu(F, w0, n)
    mu1 = direct_mu(F, w1, n)
    dft = np.fft.fft(F) / n
    # consistency check between direct sum and FFT bin 1
    assert abs(complex(dft[1]) - mu1) < 1e-9, (abs(complex(dft[1]) - mu1))
    mags = np.abs(dft)
    max_nonzero = float(np.max(mags[1:]))
    max_freq = int(np.argmax(mags[1:]) + 1)
    rms = float(np.sqrt(np.mean(mags ** 2)))
    return mu0, mu1, max_nonzero, max_freq, rms


# ---------------------------------------------------------------------------
# Phase unwrapping / bit recovery from noisy single-frequency means
# ---------------------------------------------------------------------------
def cn_error(rng, shape, r0):
    """Complex Gaussian estimator error: real/imag std sqrt(1/(2*r0))."""
    s = math.sqrt(1.0 / (2.0 * r0))
    return rng.normal(0.0, s, size=shape) + 1j * rng.normal(0.0, s, size=shape)


def decode_adaptive_run(measure_phase, k_true, n, tol_cycles=0.075):
    """Adaptive residual unwrapping; returns recovered s and success flag.

    In the toy simulation k_true is used only to compute the scalar of the
    residual point [M](Q-[s]G)=[M(k-s)]G; the decoder itself updates only s.
    """
    # initial measurement of Q=[k]G
    y0 = measure_phase(k_true % n)
    k0 = int(round(n * y0)) % n
    s = k0
    e = (k_true - s) % n
    if e > n // 2:
        e -= n
    R = min(n / 2.0, tol_cycles * n + 1.0)
    rounds = 0
    max_rounds = 4 * int(math.ceil(math.log2(n))) + 20
    while R >= 0.5 and rounds < max_rounds:
        M = int(n / (3.0 * R))
        if M < 1:
            M = 1
        # residual target R' = [M](Q - [s]G) = [M(k-s)]G
        scalar = (M * ((k_true - s) % n)) % n
        y = measure_phase(scalar)
        # signed cycles in [-1/2,1/2)
        z = ((y + 0.5) % 1.0) - 0.5
        e_hat = int(round(n * z / M))
        # normalize representative (e_hat is small)
        s = (s + e_hat) % n
        R = n * tol_cycles / M + 0.5
        rounds += 1
        # If the residual is already zero, the next measurements are ~0 mod 1.
        if (k_true - s) % n == 0:
            # still allow loop bound; break early
            break
    return s, (s == k_true % n), rounds


def intersect_intervals(i_list, a, b):
    out = []
    for (l, r) in i_list:
        nl = max(l, a)
        nr = min(r, b)
        if nl <= nr:
            out.append((nl, nr))
    return out


def decode_doubling_bits(observations, n, tol):
    """Unwrap [2^i]Q phases by backward interval propagation.

    observations[i] is a noisy copy of frac(2^i k / n) in cycles, with
    |noise| <= tol (tol < 1/4).  Returns list of candidate residue classes
    compatible with all arcs; typically one integer k.
    """
    L = len(observations)
    # arcs in [0,1) centered at y with radius tol
    def arc(y):
        y %= 1.0
        l = y - tol
        r = y + tol
        if l < 0:
            return [(0.0, r), (l + 1.0, 1.0)]
        if r > 1:
            return [(l, 1.0), (0.0, r - 1.0)]
        return [(l, r)]

    S = arc(observations[-1])
    # backward from z_L to z_0, intersect with arc at each level
    for i in range(L - 2, -1, -1):
        pre = []
        for (l, r) in S:
            # preimage of [l,r] under z -> 2z mod 1: [l/2,r/2] and shifted 1/2
            pre.append((l / 2.0, r / 2.0))
            pre.append((l / 2.0 + 0.5, r / 2.0 + 0.5))
        # merge/clip to [0,1]
        pre = [(max(0.0, l), min(1.0, r)) for (l, r) in pre if l <= 1.0 and r >= 0.0]
        S = []
        ai = arc(observations[i])
        for p in pre:
            S.extend(intersect_intervals([p], *ai[0]))
            if len(ai) > 1:
                S.extend(intersect_intervals([p], *ai[1]))
        if not S:
            return []
        # merge overlapping intervals
        S.sort()
        merged = [S[0]]
        for l, r in S[1:]:
            if l <= merged[-1][1] + 1e-15:
                merged[-1] = (merged[-1][0], max(merged[-1][1], r))
            else:
                merged.append((l, r))
        S = merged
    cands = set()
    for (l, r) in S:
        kl = int(math.floor(n * l)) - 1
        kr = int(math.ceil(n * r)) + 1
        if kr - kl > 50:
            # sample interval evenly if it is unexpectedly wide
            pts = [l, r, 0.5 * (l + r)]
            ks = [int(round(n * t)) % n for t in pts]
        else:
            ks = list(range(kl, kr + 1))
        for k in ks:
            if 0 <= k < n:
                ok = True
                for i, y in enumerate(observations):
                    z = ((pow(2, i, n) * k) % n) / n
                    d = abs((y - z + 0.5) % 1.0 - 0.5)
                    if d > tol + 1e-12:
                        ok = False
                        break
                if ok:
                    cands.add(k)
    return sorted(cands)


# ---------------------------------------------------------------------------
# Main diagnostic
# ---------------------------------------------------------------------------
def main():
    t_start = time.time()
    rng_master = random.Random(SEED)
    rng_np = np.random.default_rng(SEED)

    print("=" * 100)
    print("SINGLE-FREQUENCY COMPLEX PHASE RECOVERY (Codex priority 2) - small-field diagnostic")
    print("Ordinary prime-field curves, prime n, G generator; toy known-label diagnostics only.")
    print("No O(n^(1/3)) or ECDLP claim; tests whether preregistered features exhibit coherence.")
    print("=" * 100)

    # ------------------------------------------------------------------
    # A. Fixture verification + feature definitions
    # ------------------------------------------------------------------
    print("\n[A] Fixtures and preregistered features")
    print("  Features F(P)=exp(2*pi*i*f(P)/p), F=0 at poles/O:")
    print("    x (D=2), y (D=3),")
    print("    orbit-pole f=y*sum_{j=1}^M w_j/(x-x([j]G)) with M=floor(n^(1/3)/2), D=2M+1,")
    print("    residues w_j = j (lin), j^2 (quad), 1 (unif; log derivative), 1/j (invj).")
    print("  Controls per fixture: 8 random residues on same orbit poles (RW),")
    print("                        8 random pole locations J with w_j=j (RP).")
    print("  Frequencies: xi=1 primary; xi=0 and all-frequency max also recorded.")
    print("  KS ceiling: |mu_xi| <= 2*D*sqrt(p)/n  =>  |mu_xi|*sqrt(n)/D <= 2*sqrt(p/n).")

    fixtures_info = OrderedDict()
    hdr = ("fixture", "p", "n", "M", "D", "n^(1/3)", "n^(-1/6)",
           "sqrt(p/n)", "KS_R", "order_ok", "count_ok")
    print("\n  " + " ".join(f"{h:>9}" for h in hdr))
    for (name, p, a, b, n, G) in FIXTURES:
        assert sp.isprime(p) and sp.isprime(n)
        assert (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p != 0
        gx, gy = G
        assert (gy * gy - (gx * gx * gx + a * gx + b)) % p == 0
        assert _ec_mul(n, G, p, a) is None
        cnt = point_count(p, a, b)
        assert cnt == n, (name, cnt, n)
        M = max(1, int((n ** (1.0 / 3.0)) // 2))
        D = 2 * M + 1
        R_KS = 2.0 * math.sqrt(p / n)
        fixtures_info[name] = dict(name=name, p=p, a=a, b=b, n=n, G=G, M=M, D=D,
                                   R_KS=R_KS, n13=n ** (1.0 / 3.0),
                                   nth=n ** (-1.0 / 6.0))
        print("  " + f"{name:>9} {p:9d} {n:9d} {M:9d} {D:9d} "
              f"{n ** (1.0 / 3.0):9.3f} {n ** (-1.0 / 6.0):9.4f} "
              f"{math.sqrt(p / n):9.4f} {R_KS:9.4f} {'yes':>9} {'yes':>9}")

    # ------------------------------------------------------------------
    # B. Build all features, verify numerator, compute direct sums
    # ------------------------------------------------------------------
    print("\n[B] Numerator construction, direct sums and coherence")
    print("  (Direct sums: mu0=mean F, mu1=mean F*exp(-2*pi*i*a/n); FFT for full spectrum.)")

    all_results = OrderedDict()
    numerator_stats = OrderedDict()

    for name, info in fixtures_info.items():
        p, a, b, n, G, M, D = (info["p"], info["a"], info["b"], info["n"],
                               info["G"], info["M"], info["D"])
        x_arr, y_arr = build_orbit(p, a, G, n)
        # Verify orbit indexing on a few points: P_{a+k} = P_a + P_k
        for kk in [1, 2, min(7, n - 1), n - 1]:
            for aa in [0, 1, min(3, n - 1)]:
                if aa == 0 or kk == 0:
                    continue
                P = ec_add((int(x_arr[aa]), int(y_arr[aa])),
                           (int(x_arr[kk]), int(y_arr[kk])), p, a)
                idx = (aa + kk) % n
                if idx == 0:
                    assert P is None
                else:
                    assert P == (int(x_arr[idx]), int(y_arr[idx]))

        # direct-sum weights
        idx = np.arange(n, dtype=np.float64)
        w1 = np.exp(-1j * TWO_PI * idx / n)
        w0 = np.ones(n, dtype=np.complex128)

        # Basic features x, y
        mask_aff = np.ones(n, dtype=bool)
        mask_aff[0] = False
        Fx = feature_from_mod_function(x_arr.copy(), mask_aff, p)
        Fy = feature_from_mod_function(y_arr.copy(), mask_aff, p)

        # Orbit pole locations j=1..M
        roots_orbit = [int(x_arr[j]) % p for j in range(1, M + 1)]
        assert len(set(roots_orbit)) == M
        H_orbit = build_H(roots_orbit, p)
        Hvals_orbit = eval_poly_np(H_orbit, x_arr, p)
        # exact number of pole places on the orbit should be D=2M+1 (incl. O)
        pole_places = int(np.sum(Hvals_orbit[1:] == 0)) + 1  # exclude O sentinel, + O
        assert pole_places == D, (name, pole_places, D)
        invH_orbit = batch_inverse_np(Hvals_orbit, p)

        weight_schemes = OrderedDict()
        weight_schemes["lin"] = [j % p for j in range(1, M + 1)]
        weight_schemes["quad"] = [(j * j) % p for j in range(1, M + 1)]
        weight_schemes["unif"] = [1] * M
        weight_schemes["invj"] = [pow(j, p - 2, p) for j in range(1, M + 1)]

        # numerator consistency checks (H(x_j)=0, A(x_j)=w_j H'(x_j))
        verify_idx = [1, 2, min(5, n - 1), min(11, n - 1), n // 2, n - 1]
        # add random nonpole sample indices
        rr = random.Random(SEED + p)
        for _ in range(10):
            verify_idx.append(rr.randrange(1, n))

        res = dict(n=n, p=p, D=D, M=M, R_KS=info["R_KS"],
                   n13=info["n13"], nth=info["nth"],
                   features={}, controls={"RW": [], "RP": []},
                   spectrum={}, numerator={})

        # x,y
        for key, F, Dk in [("x", Fx, 2), ("y", Fy, 3)]:
            mu0, mu1, maxnz, maxfreq, rms = sums_for_feature(F, w0, w1)
            res["features"][key] = dict(mu0=mu0, mu1=mu1, D=Dk,
                                        R=abs(mu1) * math.sqrt(n) / Dk,
                                        R0=abs(mu0) * math.sqrt(n) / Dk,
                                        maxnz=maxnz, maxfreq=maxfreq,
                                        Rmax=maxnz * math.sqrt(n) / Dk,
                                        rms=rms)
            res["spectrum"][key] = (mu0, mu1, maxnz, maxfreq, rms)

        # orbit-pole preregistered features
        for key, weights in weight_schemes.items():
            F, H, A, f_mod, mask, invH = orbit_pole_feature(
                x_arr, y_arr, roots_orbit, weights, p,
                H_poly=H_orbit, invH=invH_orbit, verify_samples=verify_idx)
            # polynomial residue check A(x_j)=w_j H'(x_j)
            for root, w in zip(roots_orbit, weights):
                Hp = eval_poly_scalar(div_linear(H, root, p), root, p)
                assert eval_poly_scalar(A, root, p) == (w % p) * Hp % p
            assert len(H) == M + 1 and len(A) == M and any(A)
            assert int(np.sum(mask)) == n - D
            mu0, mu1, maxnz, maxfreq, rms = sums_for_feature(F, w0, w1)
            res["features"][key] = dict(mu0=mu0, mu1=mu1, D=D,
                                        R=abs(mu1) * math.sqrt(n) / D,
                                        R0=abs(mu0) * math.sqrt(n) / D,
                                        maxnz=maxnz, maxfreq=maxfreq,
                                        Rmax=maxnz * math.sqrt(n) / D,
                                        rms=rms)
            res["spectrum"][key] = (mu0, mu1, maxnz, maxfreq, rms)
            res["numerator"][key] = (len(H), len(A), int(np.sum(mask)))
            if key == "lin":
                res["F_lin"] = F
                res["mu1_lin"] = mu1
                res["mu0_lin"] = mu0
                res["weights_lin"] = weights
                res["roots_orbit"] = roots_orbit

        # Random-weight controls on same orbit poles
        rw_rng = random.Random(SEED * 31 + p * 7 + 1)
        for c_i in range(N_RANDOM_WEIGHT_CONTROLS):
            w = [rw_rng.randrange(1, p) for _ in range(M)]
            F, _, _, _, _, _ = orbit_pole_feature(
                x_arr, y_arr, roots_orbit, w, p,
                H_poly=H_orbit, invH=invH_orbit)
            mu0, mu1, _, _, _ = sums_for_feature(F, w0, w1)
            R0 = abs(mu0) * math.sqrt(n) / D
            R1 = abs(mu1) * math.sqrt(n) / D
            res["controls"]["RW"].append(dict(mu0=mu0, mu1=mu1, R0=R0, R1=R1))

        # Random-pole controls: random half-orbit J, weights j
        rp_rng = random.Random(SEED * 37 + p * 11 + 2)
        half = (n - 1) // 2
        assert half >= M
        for c_i in range(N_RANDOM_POLE_CONTROLS):
            J = rp_rng.sample(range(1, half + 1), M)
            roots = [int(x_arr[j]) % p for j in J]
            w = [j % p for j in J]
            H = build_H(roots, p)
            Hvals = eval_poly_np(H, x_arr, p)
            invH = batch_inverse_np(Hvals, p)
            F, _, _, _, _, _ = orbit_pole_feature(
                x_arr, y_arr, roots, w, p, H_poly=H, invH=invH)
            mu0, mu1, _, _, _ = sums_for_feature(F, w0, w1)
            R0 = abs(mu0) * math.sqrt(n) / D
            R1 = abs(mu1) * math.sqrt(n) / D
            res["controls"]["RP"].append(dict(mu0=mu0, mu1=mu1, R0=R0, R1=R1))

        # K-S bound checks on all preregistered features, all frequencies
        # |mu_xi|*sqrt(n)/D <= 2*sqrt(p/n) = R_KS
        for key, dat in res["features"].items():
            assert dat["Rmax"] <= R_KS + 1e-8, (name, key, dat["Rmax"], R_KS)
            assert dat["R0"] <= R_KS + 1e-8
            assert dat["R"] <= R_KS + 1e-8

        all_results[name] = res

        # concise per-fixture numerator verification record
        numerator_stats[name] = {
            "M": M, "D": D, "pole_places": pole_places,
            "x_like_checks": len(res["numerator"]["lin"]) == 3,
            "sample_checked": len(verify_idx),
        }

    print("\n  Numerator/sample verification (all fixtures, each orbit-pole feature):")
    print("    H(x_j)=0, A(x_j)=w_j*H'(x_j), deg H=M, deg A<=M-1, support=n-D,")
    print("    and rational evaluation equals partial fractions on sampled points: ALL PASS.")
    print("    (Build cost in toy: naive O(M^2) polynomial ops; M<=20 here.)")

    # ------------------------------------------------------------------
    # C. Main coherence table
    # ------------------------------------------------------------------
    print("\n[C] Coherence measurements at frequency xi=1")
    print("  R(F)=|mu_1|*sqrt(n)/D(F); D(x)=2, D(y)=3, D(orbit-pole)=2M+1.")
    print("  R_rand~0.886/D is the Rayleigh random-phase mean with std 1/sqrt(n).")
    print("  Hypothesis |mu|>=n^{-1/6} means R >= n^{1/3}/D ~ 1; random means R ~ 1/D.")
    cols = ["fixture", "n", "D", "n^-1/6", "R_x", "R_y", "R_lin", "R_quad",
            "R_unif", "R_invj", "RW_med", "RW_max", "RP_med", "RP_max",
            "R_rand", "R_KS"]
    print("\n  " + " ".join(f"{c:>8}" for c in cols))
    for name, res in all_results.items():
        n = res["n"]; D = res["D"]
        fe = res["features"]
        RWr = [c["R1"] for c in res["controls"]["RW"]]
        RPr = [c["R1"] for c in res["controls"]["RP"]]
        vals = [name, n, D, res["nth"],
                fe["x"]["R"], fe["y"]["R"], fe["lin"]["R"], fe["quad"]["R"],
                fe["unif"]["R"], fe["invj"]["R"],
                float(np.median(RWr)), max(RWr),
                float(np.median(RPr)), max(RPr),
                0.8862269 / D, res["R_KS"]]
        print("  " + f"{vals[0]:>8} {vals[1]:8d} {vals[2]:8d} {vals[3]:8.4f} "
              + " ".join(f"{v:8.4f}" for v in vals[4:]))

    # Raw |mu_1| table (helps compare with n^-1/6 and 1/sqrt(n))
    print("\n  Raw |mu_1| (frequency xi=1):")
    print("  " + f"{'fixture':>8} {'n':>7} {'|mu_x|':>9} {'|mu_y|':>9} "
          + " ".join(f"{'|mu_'+k+'|':>9}" for k in ["lin", "quad", "unif", "invj"])
          + f" {'RW_med':>9} {'RP_med':>9} {'1/sqrt(n)':>9} {'n^-1/6':>9}")
    for name, res in all_results.items():
        n = res["n"]; fe = res["features"]
        RW = [abs(c["mu1"]) for c in res["controls"]["RW"]]
        RP = [abs(c["mu1"]) for c in res["controls"]["RP"]]
        print("  " + f"{name:>8} {n:7d} {abs(fe['x']['mu1']):9.4f} "
              f"{abs(fe['y']['mu1']):9.4f} "
              + " ".join(f"{abs(fe[k]['mu1']):9.4f}" for k in ["lin", "quad", "unif", "invj"])
              + f" {float(np.median(RW)):9.4f} {float(np.median(RP)):9.4f} "
              + f"{1.0/math.sqrt(n):9.4f} {res['nth']:9.4f}")

    # Frequency 0 table and all-frequency bounds
    print("\n[D] Frequency xi=0 and all-frequency Kohel-Shparlinski checks")
    print("  K-S (ANTS 2000 Thm 1/Cor 1): |sum_{P in H} omega(P) e_p(f(P))| <= 2*deg(f)*sqrt(p).")
    print("  Thus for every xi: |mu_xi| <= 2*D*sqrt(p)/n, i.e. R(F,xi) <= R_KS.")
    cols2 = ["fixture", "R0_lin", "R0_quad", "R0_unif", "R0_invj", "R0_x", "R0_y",
             "max_R0_RW", "max_R0_RP", "max_R_anyfreq", "R_KS", "pass"]
    print("\n  " + " ".join(f"{c:>10}" for c in cols2))
    for name, res in all_results.items():
        fe = res["features"]
        max_rw0 = max(c["R0"] for c in res["controls"]["RW"])
        max_rp0 = max(c["R0"] for c in res["controls"]["RP"])
        max_any = max(dat["Rmax"] for dat in fe.values())
        # controls at xi=1 and xi=0 also <= KS (direct sums)
        max_any_ctrl = max(max(c["R1"], c["R0"]) for c in
                           res["controls"]["RW"] + res["controls"]["RP"])
        max_any = max(max_any, max_any_ctrl)
        passed = max_any <= res["R_KS"] + 1e-8
        vals = [name, fe["lin"]["R0"], fe["quad"]["R0"], fe["unif"]["R0"],
                fe["invj"]["R0"], fe["x"]["R0"], fe["y"]["R0"],
                max_rw0, max_rp0, max_any, res["R_KS"], "yes" if passed else "NO"]
        print("  " + f"{vals[0]:>10} " + " ".join(f"{v:10.4f}" if isinstance(v, float)
                                                 else f"{v:>10}" for v in vals[1:]))
        assert passed

    # Check the actually observed all-frequency maxima are far below KS ceiling
    print("\n  All-frequency maxima Rmax/ R_KS:")
    ratios = []
    for name, res in all_results.items():
        fe = res["features"]
        mx = max(dat["Rmax"] for dat in fe.values())
        mx_ctrl = max(max(c["R1"], c["R0"]) for c in
                      res["controls"]["RW"] + res["controls"]["RP"])
        mx = max(mx, mx_ctrl)
        ratios.append(mx / res["R_KS"])
        print(f"    {name:>8}: max_R={mx:.4f}  KS_R={res['R_KS']:.4f}  ratio={mx/res['R_KS']:.4f}")
    print(f"  Observed all-frequency max/KS ratio range: {min(ratios):.4f}..{max(ratios):.4f} "
          f"(all below 1; no violation of the proved K-S bound).")

    # ------------------------------------------------------------------
    # E. Scaling regressions
    # ------------------------------------------------------------------
    print("\n[E] Log-log scaling across the ten sizes (n=107..64153)")
    ns = np.array([all_results[k]["n"] for k in all_results], dtype=float)
    ln = np.log(ns)

    def slope(vals):
        y = np.log(np.array(vals, dtype=float))
        A = np.vstack([ln, np.ones_like(ln)]).T
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        return float(coef[0])

    def collect_feat(key, transform=lambda dat, n: abs(dat["mu1"])):
        return [transform(all_results[k]["features"][key], all_results[k]["n"])
                for k in all_results]

    for key in ["x", "y", "lin", "quad", "unif", "invj"]:
        mus = collect_feat(key)
        Rs = collect_feat(key, lambda d, n: d["R"])
        if key in ("x", "y"):
            note = "D fixed: random R slope ~0, hypothesis R slope ~+0.167"
        else:
            note = "D~n^(1/3): random R slope ~-0.333, hypothesis R slope ~0"
        print(f"  {key:>5}: slope log|mu| vs log n = {slope(mus):+.4f} "
              f"(random -0.5, hypothesis -0.167); "
              f"slope log R vs log n = {slope(Rs):+.4f} ({note})")

    # controls median slope
    for ctype in ["RW", "RP"]:
        mus = [float(np.median([abs(c["mu1"]) for c in all_results[k]["controls"][ctype]]))
               for k in all_results]
        print(f"  {ctype:>5} median: slope log|mu| vs log n = {slope(mus):+.4f}")

    # ------------------------------------------------------------------
    # F. Monte-Carlo shifted-mean estimator tests
    # ------------------------------------------------------------------
    print("\n[F] Shifted-mean Monte-Carlo estimator (exact shift identity + RMSE)")
    # Verify exact shift identity on all fixtures for lin feature (using stored F? only stored lin)
    ident_max_err = 0.0
    for name, res in all_results.items():
        n = res["n"]; F = res["F_lin"]; mu1 = res["mu1_lin"]
        idx = np.arange(n, dtype=np.float64)
        w1 = np.exp(-1j * TWO_PI * idx / n)
        for ktest in [1, min(7, n - 1), min(37, n - 1)]:
            Fshift = np.roll(F, -ktest)  # Fshift[a]=F[(a+ktest)%n]
            mu_shift = np.dot(Fshift, w1) / n
            err = abs(mu_shift - mu1 * np.exp(1j * TWO_PI * ktest / n))
            ident_max_err = max(ident_max_err, err)
            assert err < 1e-9, (name, ktest, err)
    print(f"  Exact shifted-mean identity mu_1(Q)=exp(2*pi*i*k/n) mu_1 verified for "
          f"k in {{1,7,37}} on all 10 fixtures; max error = {ident_max_err:.2e}.")

    print("\n  Monte-Carlo estimator RMSE on T211 / T1009 (lin feature, k=37, 300 trials):")
    print("  (Estimator hat_mu=(1/r) sum_t F(P_{a_t}+Q) exp(-2*pi*i*a_t/n), a_t uniform.)")
    rng_est = np.random.default_rng(SEED + 99)
    print("  " + f"{'fixture':>8} {'r':>6} {'emp_RMSE':>12} {'theory_RMSE':>12} {'ratio':>8}")
    for name in ["T211", "T1009"]:
        res = all_results[name]
        n = res["n"]; F = res["F_lin"]; mu1 = res["mu1_lin"]
        kt = 37 % n
        idx = np.arange(n, dtype=np.float64)
        w1 = np.exp(-1j * TWO_PI * idx / n)
        exact_shift = np.dot(np.roll(F, -kt), w1) / n
        support_frac = float(np.sum(np.abs(F) ** 2) / n)
        var_base = support_frac - abs(mu1) ** 2
        for r in [64, 256, 1024, 4096]:
            trials = 300
            a_idx = rng_est.integers(0, n, size=(trials, r))
            shifted = F[(a_idx + kt) % n]
            vals = shifted * np.exp(-1j * TWO_PI * a_idx / n)
            est = vals.mean(axis=1)
            emp = float(np.sqrt(np.mean(np.abs(est - exact_shift) ** 2)))
            theory = math.sqrt(var_base / r)
            print(f"  {name:>8} {r:6d} {emp:12.5f} {theory:12.5f} {emp/theory:8.3f}")

    # Required sample counts from measured |mu_lin| for constant phase precision
    print("\n  Required samples r_req=(1-|mu|^2)/(2*eps^2*|mu|^2) for phase std eps=0.1 rad")
    print("  (lin feature, measured |mu_1|; compare with n and n^(1/3)):")
    print("  " + f"{'fixture':>8} {'n':>7} {'|mu_lin|':>10} {'r_req':>12} {'r_req/n':>10} "
          f"{'r_req/n^(1/3)':>14} {'hyp_r_req/n^(1/3)':>18}")
    for name, res in all_results.items():
        n = res["n"]; mu = abs(res["features"]["lin"]["mu1"]); D = res["D"]
        eps = 0.1
        r_req = (1.0 - mu * mu) / (2.0 * eps * eps * mu * mu) if mu > 0 else float("inf")
        # under hypothesis |mu|=n^{-1/6}, r_req/n^{1/3}=(1-n^-1/3)/(2 eps^2)
        hyp = (1.0 - n ** (-1.0 / 3.0)) / (2 * eps * eps)
        print(f"  {name:>8} {n:7d} {mu:10.4f} {r_req:12.1f} {r_req/n:10.2f} "
              f"{r_req/(n ** (1.0 / 3.0)):14.2f} {hyp:18.2f}")

    # ------------------------------------------------------------------
    # G. Phase unwrapping / bit recovery tests
    # ------------------------------------------------------------------
    print("\n[G] Phase unwrapping / bit recovery (conditional pipeline test)")
    print("  Synthetic estimator model: complex Gaussian errors variance 1/(2 r0) per")
    print("  coordinate, r0=ceil(C/|mu|^2), C=128, so ratio-phase std ~1/(2*pi*sqrt(C))")
    print("  =0.0141 cycles.  Hypothesis |mu|=n^{-1/6}; tol=0.075 cycles (5.3 sigma).")

    C_SAMP = 128
    TOL = 0.075

    # Adaptive residual decoder on synthetic noise
    print("\n  Adaptive residual phase unwrapping (growing multipliers, O(log n) means):")
    print("  " + f"{'fixture':>8} {'n':>7} {'|mu|=n^-1/6':>12} {'r0/mean':>9} "
          f"{'r0/n':>8} {'trials':>7} {'success':>8} {'avg_rounds':>10} {'tot_samp/n':>11}")
    rng_dec = np.random.default_rng(SEED + 1234)
    for name, info in fixtures_info.items():
        n = info["n"]; p = info["p"]
        mu_abs = info["nth"]  # n^{-1/6}
        mu_true = mu_abs * np.exp(1j * 0.7)  # arbitrary public phase
        r0 = int(math.ceil(C_SAMP / (mu_abs ** 2)))
        trials = 12
        rng_py = random.Random(SEED + n)
        successes = 0
        rounds_list = []
        tot_samp_rounds = 0
        for tr in range(trials):
            k_true = rng_py.randrange(1, n)
            # public reference estimate, fixed for all measurements of this target
            e_pub = (rng_dec.normal(0, math.sqrt(1 / (2 * r0)))
                     + 1j * rng_dec.normal(0, math.sqrt(1 / (2 * r0))))
            mu_hat = mu_true + e_pub

            def measure_phase(scalar, _r0=r0, _mu=mu_true, _muhat=mu_hat):
                er = (rng_dec.normal(0, math.sqrt(1 / (2 * _r0)))
                      + 1j * rng_dec.normal(0, math.sqrt(1 / (2 * _r0))))
                Mhat = _mu * np.exp(1j * TWO_PI * (scalar % n) / n) + er
                z = Mhat / _muhat
                return (math.atan2(z.imag, z.real) / TWO_PI) % 1.0

            s_rec, ok, rounds = decode_adaptive_run(measure_phase, k_true, n, TOL)
            if ok:
                successes += 1
            rounds_list.append(rounds)
            tot_samp_rounds += rounds
        avg_rounds = float(np.mean(rounds_list))
        # each round is one target mean; plus one public reference mean outside average
        tot_samp = (tot_samp_rounds / trials + 1.0) * r0
        print(f"  {name:>8} {n:7d} {mu_abs:12.4f} {r0:9d} {r0/n:8.4f} "
              f"{trials:7d} {successes:3d}/{trials:<3d} {avg_rounds:10.2f} {tot_samp/n:11.3f}")

    # Non-adaptive [2^i]Q doubling-map bit unwrapping
    print("\n  Non-adaptive [2^i]Q doubling-map interval unwrapping (backward branches):")
    print("  " + f"{'fixture':>8} {'n':>7} {'L_obs':>5} {'r0/mean':>9} "
          f"{'trials':>7} {'unique_k':>9} {'mean_cands':>10} {'tot_samp/n':>11}")
    rng_dbl = np.random.default_rng(SEED + 4321)
    for name, info in fixtures_info.items():
        n = info["n"]
        mu_abs = info["nth"]
        mu_true = mu_abs * np.exp(1j * 1.1)
        r0 = int(math.ceil(C_SAMP / (mu_abs ** 2)))
        # Shifts 2^i must separate adjacent residues: need 2^(L-1)/n > 2*tol.
        L_obs = int(math.ceil(math.log2(n))) + 2
        trials = 12
        rng_py = random.Random(SEED + 2 * n)
        unique_ok = 0
        cand_counts = []
        for tr in range(trials):
            k_true = rng_py.randrange(1, n)
            e_pub = (rng_dbl.normal(0, math.sqrt(1 / (2 * r0)))
                     + 1j * rng_dbl.normal(0, math.sqrt(1 / (2 * r0))))
            mu_hat = mu_true + e_pub
            obs = []
            for i in range(L_obs):
                scalar = (pow(2, i, n) * k_true) % n
                er = (rng_dbl.normal(0, math.sqrt(1 / (2 * r0)))
                      + 1j * rng_dbl.normal(0, math.sqrt(1 / (2 * r0))))
                Mhat = mu_true * np.exp(1j * TWO_PI * scalar / n) + er
                z = Mhat / mu_hat
                y = (math.atan2(z.imag, z.real) / TWO_PI) % 1.0
                obs.append(y)
            cands = decode_doubling_bits(obs, n, TOL)
            cand_counts.append(len(cands))
            if cands == [k_true]:
                unique_ok += 1
        tot_samp = (L_obs + 1) * r0
        print(f"  {name:>8} {n:7d} {L_obs:5d} {r0:9d} {trials:7d} "
              f"{unique_ok:3d}/{trials:<3d} {float(np.mean(cand_counts)):10.2f} {tot_samp/n:11.3f}")

    # Planted coherent feature end-to-end (actual Monte-Carlo samples on toy curves)
    print("\n  End-to-end planted-feature test (actual Monte-Carlo sampling, no Gaussian model):")
    print("  F_plant[a]=u*exp(2*pi*i*a/n)+sqrt(1-u^2)*exp(2*pi*i*phi_a), u=n^{-1/6},")
    print("  phi_a uniform random; measured |mu_1| and adaptive decoder on actual samples.")
    print("  " + f"{'fixture':>8} {'n':>6} {'u':>7} {'|mu_plant|':>10} {'r0':>7} "
          f"{'trials':>7} {'success':>9} {'avg_rounds':>10}")
    for name in ["T101", "T211", "T1009"]:
        info = fixtures_info[name]
        n = info["n"]
        u = info["nth"]
        rng_p = random.Random(SEED + 55 + n)
        phi = np.array([rng_p.random() for _ in range(n)])
        F_plant = u * np.exp(1j * TWO_PI * np.arange(n) / n) + \
            math.sqrt(1 - u * u) * np.exp(1j * TWO_PI * phi)
        idx = np.arange(n, dtype=np.float64)
        w1 = np.exp(-1j * TWO_PI * idx / n)
        mu_plant = complex(np.dot(F_plant, w1)) / n
        mu_abs2 = abs(mu_plant)
        r0 = int(math.ceil(C_SAMP / (mu_abs2 ** 2)))
        trials = 8
        successes = 0
        rounds_l = []
        for tr in range(trials):
            k_true = rng_p.randrange(1, n)
            # public reference estimate from actual random samples
            pub_idx = rng_np.integers(0, n, size=r0)
            mu_hat = np.dot(F_plant[pub_idx], w1[pub_idx]) / r0

            def measure_actual(scalar, _r0=r0, _k=None, _muhat=mu_hat):
                a_idx = rng_np.integers(0, n, size=_r0)
                vals = F_plant[(a_idx + scalar) % n] * w1[a_idx]
                Mhat = vals.mean()
                z = Mhat / _muhat
                return (math.atan2(z.imag, z.real) / TWO_PI) % 1.0

            s_rec, ok, rounds = decode_adaptive_run(measure_actual, k_true, n, TOL)
            if ok:
                successes += 1
            rounds_l.append(rounds)
        print(f"  {name:>8} {n:6d} {u:7.4f} {mu_abs2:10.4f} {r0:7d} "
              f"{trials:7d} {successes:3d}/{trials:<3d} {float(np.mean(rounds_l)):10.2f}")

    # ------------------------------------------------------------------
    # H. Summary / verdict
    # ------------------------------------------------------------------
    print("\n[H] Summary and verdict")
    all_feat_R = []
    all_ctrl_R = []
    for name, res in all_results.items():
        for k in ["lin", "quad", "unif", "invj"]:
            all_feat_R.append(res["features"][k]["R"])
        for ctype in ["RW", "RP"]:
            all_ctrl_R.extend(c["R1"] for c in res["controls"][ctype])
    # hypothesis R target ~1; random R ~1/D; show max observed vs random expectation
    print("  Preregistered orbit-pole R=|mu|*sqrt(n)/D over all 10 fixtures:")
    print(f"    range {min(all_feat_R):.4f}..{max(all_feat_R):.4f}, "
          f"median {float(np.median(all_feat_R)):.4f}")
    print(f"  All 160 random controls R range {min(all_ctrl_R):.4f}..{max(all_ctrl_R):.4f}, "
          f"median {float(np.median(all_ctrl_R)):.4f}")
    print(f"  Hypothesis threshold |mu|>=n^(-1/6) corresponds to R~1; "
          f"observed max R={max(all_feat_R + all_ctrl_R):.4f}.")
    print(f"  KS ceiling R_KS=2*sqrt(p/n) ranges "
          f"{min(r['R_KS'] for r in all_results.values()):.3f}.."
          f"{max(r['R_KS'] for r in all_results.values()):.3f}; "
          f"observed all-frequency max R/KS <= "
          f"{max(max(d['Rmax'] for d in r['features'].values()) / r['R_KS'] for r in all_results.values()):.3f}.")
    print("  Proved: K-S bound applies to every scalar frequency (unramified character);")
    print("          exact shifted-mean phase identity; Monte-Carlo variance <= 1/r;")
    print("          conditional sample complexity soft-O(build + D + |mu|^{-2}).")
    print("  Empirical: no preregistered feature or random control approaches |mu|~n^{-1/6}")
    print("             or R~1; |mu| decays at the random -1/2 slope, R at the -1/3 slope.")
    print("             Orbit-pole nonuniform residues give no visible advantage over controls.")
    print("  Open: whether any public bounded feature (outside tested families) attains")
    print("        n^{-1/6-o(1)} coherence at a known frequency; no construction known.")
    print("  Cost (conditional): O~(build + D + |mu|^{-2}) time/memory, no n-table;")
    print("        under |mu|>=n^{-1/6-o(1)} this would be O~(n^{1/3}) conditional, NOT claimed.")
    print("\n  Runtime: %.2f s" % (time.time() - t_start))


if __name__ == "__main__":
    main()
