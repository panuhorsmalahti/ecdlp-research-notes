#!/usr/bin/env python3
"""
c11_shell_integrality_toy.py  --  C11-02

Deterministic toy/audit computation for good-characteristic integrality of
Zhang's Lemma 6.1 shell system A c = 1.

Definitions (shells.tex):
  A even >=2, B=A^2+1, N0=4B, H_h=floor(h*N0^2/12)=floor(4hB^2/3),
  a_j(z)=#{(v,w) in Z^{2h}: v+A w == z mod B, ||v||^2+||w||^2 = j},
  0<=j<=H_h, z in (Z/B)^h, A_{z,j}=a_j(z).

The script is exact unless explicitly marked FFT-rounded (with exact sample-row
validation) or modular screening.  No random choices.  No ECDLP/O(n^(1/3))
claim is made.  Output is intended to be redirected to
c11_shell_integrality_output.txt.
"""
import sys, time, math, itertools
from fractions import Fraction
from math import gcd, isqrt
import numpy as np
import sympy as sp

T_START = time.time()
def elapsed(t0=None):
    return time.time() - (T_START if t0 is None else t0)

CHECKS = 0
FAILS = 0
def check(cond, msg):
    global CHECKS, FAILS
    CHECKS += 1
    ok = bool(cond)
    if not ok:
        FAILS += 1
    print(f"  [{'PASS' if ok else 'FAIL'}] {msg}")
    return ok

# ---------------------------------------------------------------------------
# Shell enumeration / orbit reduction
# ---------------------------------------------------------------------------

def one_coord_shells(A, H):
    """P[z,j] = #{(v,w) in Z^2: v+A*w == z mod B, v^2+w^2=j}, 0<=j<=H."""
    B = A * A + 1
    P = np.zeros((B, H + 1), dtype=np.int64)
    R = isqrt(H)
    for v in range(-R, R + 1):
        vv = v * v
        mw = isqrt(H - vv)
        for w in range(-mw, mw + 1):
            j = vv + w * w
            P[(v + A * w) % B, j] += 1
    return B, P

def orbit_types(A):
    """Orbits of z -> A z mod B (rotation (v,w)->(-w,v)); returns reps,sizes."""
    B = A * A + 1
    seen = set()
    reps, sizes = [], []
    for z in range(B):
        if z in seen:
            continue
        orb = [z]
        for _ in range(3):
            orb.append((A * orb[-1]) % B)
        u = sorted(set(orb))
        seen.update(u)
        reps.append(min(u))
        sizes.append(len(u))
    assert sum(sizes) == B
    return B, reps, sizes

def orbit_multisets(A, h):
    B, reps, sizes = orbit_types(A)
    multis = list(itertools.combinations_with_replacement(range(len(reps)), h))
    multsizes = []
    for ms in multis:
        cnt = {}
        for t in ms:
            cnt[t] = cnt.get(t, 0) + 1
        # ordered h-tuples of coordinates with this multiset of orbit types:
        c = math.factorial(h)
        for t, m in cnt.items():
            c = c // math.factorial(m)
            c *= sizes[t] ** m
        multsizes.append(c)
    assert sum(multsizes) == B ** h
    return B, reps, sizes, multis, multsizes

def build_rows_direct(A, h, H, check_rotation=True):
    """Exact integer rows indexed by distinct orbit multisets."""
    B, reps, sizes, multis, msizes = orbit_multisets(A, h)
    _, P = one_coord_shells(A, H)
    if check_rotation:
        for z in range(B):
            assert np.array_equal(P[z], P[(A * z) % B])
    rows = np.zeros((len(multis), H + 1), dtype=np.int64)
    for idx, ms in enumerate(multis):
        poly = np.array([1], dtype=np.int64)
        for t in ms:
            poly = np.convolve(poly, P[reps[t]])[:H + 1]
        rows[idx, :len(poly)] = poly
    return B, reps, sizes, multis, msizes, rows

def build_rows_fft(A, h, H):
    """FFT-rounded integer rows; caller validates sample rows exactly."""
    B, reps, sizes, multis, msizes = orbit_multisets(A, h)
    _, P = one_coord_shells(A, H)
    L = 1
    while L < h * H + 1:
        L *= 2
    Fs = [np.fft.rfft(P[r].astype(np.float64), L) for r in reps]
    rows = np.zeros((len(multis), H + 1), dtype=np.int64)
    for idx, ms in enumerate(multis):
        prod = np.ones(L // 2 + 1, dtype=np.complex128)
        for t in ms:
            prod *= Fs[t]
        poly = np.rint(np.fft.irfft(prod, L))[:H + 1]
        assert np.max(np.abs(poly)) < 2.0 ** 52
        rows[idx] = poly.astype(np.int64)
    return B, reps, sizes, multis, msizes, rows, P

def validate_rows_direct(rows, multis, reps, P, H, indices):
    for idx in indices:
        poly = np.array([1], dtype=np.int64)
        for t in multis[idx]:
            poly = np.convolve(poly, P[reps[t]])[:H + 1]
        if not np.array_equal(poly, rows[idx]):
            return False, idx
    return True, None

# ---------------------------------------------------------------------------
# Exact column HNF in Z^R and rational coordinate solve
# ---------------------------------------------------------------------------

def egcd(a, b):
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    if old_r < 0:
        return -old_r, -old_s, -old_t
    return old_r, old_s, old_t

def col_hnf_exact(rows):
    """Exact column Hermite/row-echelon Z-basis of col_Z(rows)."""
    R = len(rows)
    N = len(rows[0])
    piv, basis = [], []
    for j in range(N):
        v = [int(rows[i][j]) for i in range(R)]
        inserted = False
        idx = 0
        while idx < len(piv):
            p = piv[idx]
            q = -1
            for r in range(R):
                if v[r] != 0:
                    q = r
                    break
            if q == -1:
                inserted = True
                break
            if q < p:
                if v[q] < 0:
                    v = [-x for x in v]
                piv.insert(idx, q)
                basis.insert(idx, v)
                inserted = True
                break
            if q > p:
                idx += 1
                continue
            h = basis[idx]
            a, b = h[p], v[p]
            g, s, t = egcd(a, b)
            bg, ag = b // g, a // g
            hnew = [s * h[r] + t * v[r] for r in range(R)]
            vnew = [-bg * h[r] + ag * v[r] for r in range(R)]
            basis[idx] = hnew
            v = vnew
            idx += 1
        if not inserted:
            q = -1
            for r in range(R):
                if v[r] != 0:
                    q = r
                    break
            if q != -1:
                if v[q] < 0:
                    v = [-x for x in v]
                piv.append(q)
                basis.append(v)
    return piv, basis

def solve_hnf_coords(piv, basis, R, b=1):
    s = len(piv)
    M = [[Fraction(basis[j][piv[i]]) for j in range(s)] + [Fraction(b)]
         for i in range(s)]
    for c in range(s):
        pos = None
        for r in range(c, s):
            if M[r][c] != 0:
                pos = r
                break
        if pos is None:
            raise ZeroDivisionError("singular pivot block")
        if pos != c:
            M[c], M[pos] = M[pos], M[c]
        pv = M[c][c]
        for r in range(c + 1, s):
            if M[r][c] != 0:
                fac = M[r][c] / pv
                for k in range(c, s + 1):
                    M[r][k] -= fac * M[c][k]
    x = [Fraction(0)] * s
    for i in range(s - 1, -1, -1):
        val = M[i][s] - sum(M[i][k] * x[k] for k in range(i + 1, s))
        x[i] = val / M[i][i]
    consistent = all(
        sum(Fraction(basis[j][r]) * x[j] for j in range(s)) == Fraction(b)
        for r in range(R)
    )
    den = 1
    for f in x:
        den = den * f.denominator // gcd(den, f.denominator)
    maxbits = max((abs(f.numerator).bit_length() for f in x), default=0)
    return consistent, x, den, maxbits

# ---------------------------------------------------------------------------
# Modular linear algebra over F_p
# ---------------------------------------------------------------------------

def solve_mod_rref(A, b, p):
    """RREF of A with RHS b mod p.  If consistent returns free-zero solution.
    Consistency is exactly the condition that every left-null functional
    annihilates b (b=1 tests the candidate mod-p relation statement)."""
    M = (A % p).astype(np.int64).copy()
    rhs = (b % p).astype(np.int64).copy()
    R, C = M.shape
    r = 0
    pivcols = []
    for c in range(C):
        col = M[r:, c]
        nz = np.nonzero(col)[0]
        if len(nz) == 0:
            continue
        piv = r + int(nz[0])
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
            rhs[[r, piv]] = rhs[[piv, r]]
        pv = int(M[r, c]) % p
        if p > 2:
            inv = pow(pv, p - 2, p)
            if inv != 1:
                M[r, c:] = (M[r, c:] * inv) % p
                rhs[r] = (rhs[r] * inv) % p
        colv = M[:, c].copy()
        colv[r] = 0
        idx = np.nonzero(colv)[0]
        if len(idx):
            factors = colv[idx]
            M[idx, c:] = (M[idx, c:] - factors[:, None] * M[r, c:]) % p
            rhs[idx] = (rhs[idx] - factors * rhs[r]) % p
        pivcols.append(c)
        r += 1
        if r == R:
            break
    ok = True
    if r < R and np.any((rhs[r:] % p) != 0):
        ok = False
    c0 = None
    if ok:
        c0 = np.zeros(C, dtype=np.int64)
        for i, c in enumerate(pivcols):
            c0[c] = rhs[i] % p
    return ok, c0, r, pivcols

def left_null_mod_tracked(A, p):
    """Return (rank, U_zero_rows) where U*A is RREF mod p; zero rows give a
    basis of the left nullspace mod p."""
    M = (A % p).astype(np.int64)
    R, C = M.shape
    U = np.eye(R, dtype=np.int64)
    r = 0
    for c in range(C):
        col = M[r:, c]
        nz = np.nonzero(col)[0]
        if len(nz) == 0:
            continue
        piv = r + int(nz[0])
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
            U[[r, piv]] = U[[piv, r]]
        inv = pow(int(M[r, c]), p - 2, p)
        if inv != 1:
            M[r, c:] = (M[r, c:] * inv) % p
            U[r] = (U[r] * inv) % p
        colv = M[:, c].copy()
        colv[r] = 0
        idx = np.nonzero(colv)[0]
        if len(idx):
            factors = colv[idx]
            M[idx, c:] = (M[idx, c:] - factors[:, None] * M[r, c:]) % p
            U[idx] = (U[idx] - factors[:, None] * U[r]) % p
        r += 1
        if r == R:
            break
    return r, U[r:].copy()

# ---------------------------------------------------------------------------
# p-adic diagonalization mod p^K (for lifting tests; small matrices)
# ---------------------------------------------------------------------------

def padic_solve_mod(A, b, p, K):
    mod = p ** K
    M = (A % mod).astype(np.int64).copy()
    rhs = (b % mod).astype(np.int64).copy()
    R, N = M.shape
    r = 0
    pivvals = []
    reason = None
    while r < R and r < N:
        sub = M[r:, r:N] % mod
        if not np.any(sub != 0):
            break
        best_v = None
        loc = None
        for v in range(K):
            mask = (sub % (p ** (v + 1))) != 0
            if np.any(mask):
                best_v = v
                loc = np.argwhere(mask & ((sub % (p ** v)) == 0))
                break
        if best_v is None:
            break
        bi = r + int(loc[0][0])
        bj = r + int(loc[0][1])
        if bi != r:
            M[[r, bi]] = M[[bi, r]]
            rhs[[r, bi]] = rhs[[bi, r]]
        if bj != r:
            M[:, [r, bj]] = M[:, [bj, r]]
        pv = int(M[r, r]) % mod
        pv_div = p ** best_v
        if pv % pv_div != 0:
            raise RuntimeError("padic divisibility failure")
        u = (pv // pv_div) % (p ** (K - best_v))
        uinv = pow(int(u), -1, p ** (K - best_v))
        row = M[r, :] % mod
        qs = np.zeros(N, dtype=np.int64)
        for j in range(r + 1, N):
            x = int(row[j]) % mod
            if x == 0:
                continue
            if x % pv_div != 0:
                raise RuntimeError("padic row divisibility failure")
            qs[j] = ((x // pv_div) * uinv) % (p ** (K - best_v))
        nzq = np.nonzero(qs)[0]
        if len(nzq):
            M[:, nzq] = (M[:, nzq] - M[:, r][:, None] * qs[nzq][None, :]) % mod
        col = M[:, r] % mod
        for i in range(r + 1, R):
            x = int(col[i]) % mod
            if x == 0:
                continue
            if x % pv_div != 0:
                raise RuntimeError("padic column divisibility failure")
            q = ((x // pv_div) * uinv) % (p ** (K - best_v))
            M[i, :] = (M[i, :] - q * M[r, :]) % mod
            rhs[i] = (rhs[i] - q * rhs[r]) % mod
        pivvals.append(best_v)
        r += 1
    ok = True
    for i in range(r, R):
        if int(rhs[i]) % mod != 0:
            ok = False
            reason = f"residual row {i} rhs={int(rhs[i])%mod} mod {mod}"
            break
    if ok:
        # diagonal entry p^v * unit; equation solvable mod p^K iff p^v | rhs
        rr = 0
        for i in range(r):
            # after clearing, pivot is at (i,i) mod p^K? Track rhs rows unchanged by col ops
            v = pivvals[i]
            if int(rhs[i]) % (p ** v) != 0:
                ok = False
                reason = (f"pivot {i} valuation {v} does not divide "
                          f"rhs {int(rhs[i])%mod} mod {mod}")
                break
    return ok, pivvals, reason

# ---------------------------------------------------------------------------
# Minimal cutoffs / exact rational solves
# ---------------------------------------------------------------------------

def find_min_cutoff_mod(rows, p=1000000007):
    R, C = rows.shape
    basis = []
    rvec = np.ones(R, dtype=np.int64)
    for j in range(C):
        v = rows[:, j].copy() % p
        for piv, br in basis:
            c = int(v[piv])
            if c:
                v = (v - c * br) % p
        nz = np.nonzero(v)[0]
        if len(nz):
            piv = int(nz[0])
            inv = pow(int(v[piv]), p - 2, p)
            v = (v * inv) % p
            basis.append((piv, v))
            c = int(rvec[piv])
            if c:
                rvec = (rvec - c * v) % p
        if not np.any(rvec):
            return j, len(basis)
    return None, len(basis)

def exact_rational_solve(M):
    R, C = M.shape
    Ms = sp.Matrix([[int(x) for x in M[i]] for i in range(R)])
    b = sp.ones(R, 1)
    sol, params = Ms.gauss_jordan_solve(b)
    sol = sol.subs({q: 0 for q in params})
    ok = (Ms * sol - b).is_zero_matrix
    if not ok:
        return None
    weights = [Fraction(int(sp.numer(x)), int(sp.denom(x))) for x in sol]
    support = sum(1 for f in weights if f != 0)
    denlcm = 1
    for f in weights:
        denlcm = denlcm * f.denominator // gcd(denlcm, f.denominator)
    return weights, support, denlcm

# ===========================================================================
# MAIN
# ===========================================================================

def main():
    print("=" * 78)
    print("C11-02 GOOD-CHARACTERISTIC SHELL INTEGRALITY: DETERMINISTIC TOY/AUDIT")
    print("=" * 78)
    print("Definitions: B=A^2+1, N0=4B, H_h=floor(h*N0^2/12)=floor(4hB^2/3),")
    print("a_j(z)=#{(v,w): v+A w = z mod B, ||v||^2+||w||^2=j}; system A c = 1.")
    print("Good prime: p does not divide 2B.  Bad prime: p | 2B (includes p=2).")
    print("No ECDLP or O(n^(1/3)) claim.  All results deterministic.\n")

    # -----------------------------------------------------------------------
    print("-" * 78)
    print("PART 1. CUTOFFS AND ORBIT REDUCTION")
    print("-" * 78)
    grid = [(2, 5), (4, 17), (6, 37), (8, 65)]
    expected_H = {
        (5, 1): 33, (5, 2): 66, (5, 3): 100,
        (17, 1): 385, (17, 2): 770, (17, 3): 1156,
        (37, 1): 1825, (37, 2): 3650, (37, 3): 5476,
        (65, 1): 5633, (65, 2): 11266, (65, 3): 16900,
    }
    for B, h in [(5, 1), (5, 2), (5, 3), (17, 1), (17, 2), (17, 3),
                 (37, 1), (37, 2), (37, 3), (65, 1), (65, 2), (65, 3)]:
        Hf = (h * (4 * B) ** 2) // 12
        Hq = (4 * h * B * B) // 3
        assert Hf == Hq == expected_H[(B, h)]
    check(True, "H_h=floor(h*(4B)^2/12)=floor(4hB^2/3) for all 12 grid pairs")
    for A in [2, 4, 6, 8]:
        B, reps, sizes = orbit_types(A)
        print(f"  A={A}, B={B}: one-coordinate rotation orbit types m={len(reps)}, "
              f"sizes={sizes}, sum={sum(sizes)}")
        check(sum(sizes) == B and B == A * A + 1,
              f"B={B}: orbit sizes partition B (rotation z->Az mod B)")
    for B, A, h in [(5, 2, 2), (5, 2, 3), (17, 4, 2), (17, 4, 3),
                    (37, 6, 2), (37, 6, 3), (65, 8, 2), (65, 8, 3)]:
        Bv, reps, sizes, multis, msizes = orbit_multisets(A, h)
        assert Bv == B
        print(f"  B={B}, h={h}: orbit-multiset rows R={len(multis)}, "
              f"label partition sum={sum(msizes)}=B^h={B**h}")
        check(sum(msizes) == B ** h, f"B={B}, h={h}: multiset orbit sizes sum to B^h")

    # -----------------------------------------------------------------------
    print("\n" + "-" * 78)
    print("PART 2. EXACT COLUMN HNF POSITIVE CONTROLS (PAPER CUTOFFS)")
    print("-" * 78)
    print("Each HNF is an exact Z-basis of col_Z(A).  Integer coordinates x")
    print("with H x = 1 certify 1 in A Z^N (an integer shell solution, e_p=0 all p).")
    hnf_systems = [
        (2, 1, 33, "direct"), (2, 2, 66, "direct"), (2, 3, 100, "direct"),
        (4, 1, 385, "direct"), (4, 2, 770, "direct"), (4, 3, 1156, "direct"),
        (6, 1, 1825, "direct"), (6, 2, 3650, "direct"),
        (8, 1, 5633, "direct"),
    ]
    paper_exact = {}
    hnf_rows_store = {}
    for A, h, H, mode in hnf_systems:
        t0 = time.time()
        B, reps, sizes, multis, msizes, rows = build_rows_direct(A, h, H)
        R, N = rows.shape
        piv, basis = col_hnf_exact(rows.tolist())
        ok, x, den, maxbits = solve_hnf_coords(piv, basis, R, b=1)
        dt = time.time() - t0
        print(f"  B={B:2d} h={h} H={H:4d}: R={R:2d}, N={N:4d}, rank={len(piv):2d}, "
              f"consistent={ok}, lcm_den={den}, coord_bits<={maxbits}, max_entry={int(rows.max())}, "
              f"time={dt:.2f}s")
        check(ok and den == 1,
              f"B={B},h={h},H={H}: integer HNF coordinates => 1 in A Z^N, e_p=0 all p")
        paper_exact[(B, h)] = dict(A=A, H=H, R=R, N=N, rank=len(piv),
                                   rows=rows, multis=multis, reps=reps,
                                   time=dt, mode=mode)
        hnf_rows_store[(B, h)] = rows
    check(len(paper_exact) == 9, "9 exact HNF paper-cutoff systems certified integral")

    # Cross-check C10-6/C9-3 values on B=5,17
    expected_ranks = {(5, 1): 2, (5, 2): 3, (5, 3): 4,
                      (17, 1): 5, (17, 2): 15, (17, 3): 34,
                      (37, 1): 10, (37, 2): 54, (65, 1): 17}
    for key, val in expected_ranks.items():
        check(paper_exact[key]["rank"] == val,
              f"rank_Q(A) at B={key[0]},h={key[1]} equals {val}")
    check(paper_exact[(5, 2)]["H"] == 66 and paper_exact[(17, 3)]["N"] == 1157,
          "C10-6/C9-3 cutoff cross-check: B=5,h=2,H=66; B=17,h=3,N=1157")

    # -----------------------------------------------------------------------
    print("\n" + "-" * 78)
    print("PART 3. PAPER-CUTOFF MODULAR SCREENING (GOOD AND BAD PRIMES SEPARATELY)")
    print("-" * 78)
    prime_lists = {
        5: ([3, 7, 11], [2, 5]),
        17: ([3, 5, 7, 11], [2, 17]),
        37: ([3, 5, 7, 11], [2, 37]),
        65: ([3, 7, 11, 17], [2, 5, 13]),
    }
    paper_mod_cells = []
    mod_rows_store = {}
    # B=5,17,37 h1/h2 and B=65 h1: use stored exact rows
    for key, rec in paper_exact.items():
        mod_rows_store[key] = rec["rows"]
    # B=37 h3 and B=65 h2: FFT-rounded rows + exact sample validation
    for A, h in [(6, 3), (8, 2)]:
        t0 = time.time()
        B = A * A + 1
        H = (4 * h * B * B) // 3
        Bv, reps, sizes, multis, msizes, rows, P = build_rows_fft(A, h, H)
        idxs = [0, len(multis) // 2, len(multis) - 1] if h == 2 else [0, 111, len(multis) - 1]
        okv, badidx = validate_rows_direct(rows, multis, reps, P, H, idxs)
        print(f"  Built FFT-rounded rows B={B},h={h}: shape={rows.shape}, max_entry={int(rows.max())}, "
              f"exact sample validation {len(idxs)} rows: {okv} (time={time.time()-t0:.2f}s)")
        check(okv, f"B={B},h={h}: FFT-rounded rows agree exactly on sample rows {idxs}")
        mod_rows_store[(B, h)] = rows
        paper_exact[(B, h)] = dict(A=A, H=H, R=rows.shape[0], N=rows.shape[1],
                                   rows=rows, multis=multis, reps=reps,
                                   time=time.time() - t0, mode="fft-validated")

    # Exact rational rank / left-null certificates for the two larger systems
    print("\n  Exact left-null certificates (signed residues mod 10^9+7 verified over Z):")
    exact_rank_cert = {}
    for B, h in [(65, 2), (37, 3)]:
        rows = mod_rows_store[(B, h)]
        R, N = rows.shape
        t0 = time.time()
        rmod, Uz = left_null_mod_tracked(rows, 1000000007)
        V = np.where(Uz > 1000000007 // 2, Uz - 1000000007, Uz).astype(np.int64)
        exact_rel_ok = True
        sums_zero = True
        for i in range(V.shape[0]):
            prod = V[i] @ rows
            if np.any(prod != 0):
                exact_rel_ok = False
            if int(V[i].sum()) != 0:
                sums_zero = False
        independent = (V.shape[0] == R - rmod)
        maxcoef = int(np.abs(V).max()) if V.size else 0
        dt = time.time() - t0
        print(f"    B={B},h={h}: rank_p={rmod}, R={R}, exact left-null rows={V.shape[0]}, "
              f"max|coef|={maxcoef}, exact b^T A=0: {exact_rel_ok}, all sums=0: {sums_zero}, "
              f"time={dt:.2f}s")
        check(exact_rel_ok and sums_zero and independent,
              f"B={B},h={h}: exact rational rank={rmod}, full left-null basis has coefficient sum 0")
        exact_rank_cert[(B, h)] = dict(rank=rmod, nullity=V.shape[0],
                                       maxcoef=maxcoef, time=dt)
        paper_exact[(B, h)]["rank"] = rmod

    # Modular cells for all paper systems
    for B, h in [(5, 1), (5, 2), (5, 3), (17, 1), (17, 2), (17, 3),
                 (37, 1), (37, 2), (37, 3), (65, 1), (65, 2)]:
        rows = mod_rows_store[(B, h)]
        R, N = rows.shape
        rQ = paper_exact[(B, h)]["rank"]
        print(f"\n  B={B}, h={h}, H={paper_exact[(B,h)]['H']}, R={R}, N={N}, rank_Q={rQ}:")
        goods, bads = prime_lists[B]
        for p in goods + bads:
            kind = "good" if p not in bads else "bad "
            ones = np.ones(R, dtype=np.int64)
            t1 = time.time()
            ok, c0, rp, pivcols = solve_mod_rref(rows, ones, p)
            solved_ok = False
            if ok:
                solved_ok = bool(np.all((rows @ c0 - ones) % p == 0))
            dt = time.time() - t1
            print(f"    p={p:2d} ({kind}): rank_p={rp:3d}, left_null_dim={R-rp:3d}, "
                  f"mod-p solve ok={ok}, verified={solved_ok}, rank_p==rank_Q:{rp==rQ}, "
                  f"support={int(np.count_nonzero(c0)) if ok else 0}/{N}, t={dt:.2f}s")
            check(ok and solved_ok,
                  f"B={B},h={h},p={p} ({kind.strip()}): A c=1 solvable mod p / left-null sums zero")
            paper_mod_cells.append(dict(B=B, h=h, p=p, kind=kind.strip(),
                                        rank=rp, rankQ=rQ, ok=ok, H=paper_exact[(B,h)]["H"]))
    # extra bad-prime note for exact systems where rank drops
    print("\n  Summary of paper-cutoff modular cells:")
    n_good = sum(1 for c in paper_mod_cells if c["kind"] == "good")
    n_bad = sum(1 for c in paper_mod_cells if c["kind"] == "bad")
    n_drop_good = sum(1 for c in paper_mod_cells if c["kind"] == "good" and c["rank"] < c["rankQ"])
    n_drop_bad = sum(1 for c in paper_mod_cells if c["kind"] == "bad" and c["rank"] < c["rankQ"])
    n_fail_good = sum(1 for c in paper_mod_cells if c["kind"] == "good" and not c["ok"])
    n_fail_bad = sum(1 for c in paper_mod_cells if c["kind"] == "bad" and not c["ok"])
    print(f"    paper cells: {len(paper_mod_cells)} total = {n_good} good + {n_bad} bad; "
          f"good rank drops={n_drop_good}, good inconsistency={n_fail_good}; "
          f"bad rank drops={n_drop_bad}, bad inconsistency={n_fail_bad}")
    check(n_fail_good == 0 and n_fail_bad == 0,
          "At paper cutoff H_h, all tested good and bad prime cells are mod-p consistent")
    check(n_drop_good == 0,
          "At paper cutoff H_h, no tested good prime drops rank; all good tested cells are p-saturated")

    # -----------------------------------------------------------------------
    print("\n" + "-" * 78)
    print("PART 4. MINIMAL-CUTOFF DATA AND TRUNCATED NEGATIVE CONTROLS")
    print("-" * 78)
    # New minimal cutoffs for A=6 (B=37), A=8 (B=65), h=1,2 by modular screening + exact solve
    min_data = {}
    for A, h, Hmax in [(6, 1, 20), (6, 2, 50), (8, 1, 40), (8, 2, 120)]:
        B = A * A + 1
        Bv, reps, sizes, multis, msizes, rows = build_rows_direct(A, h, Hmax)
        Hmin, rk = find_min_cutoff_mod(rows)
        M = rows[:, :Hmin + 1]
        sol = exact_rational_solve(M)
        assert sol is not None
        weights, support, denlcm = sol
        min_data[(B, h)] = dict(Hmin=Hmin, rank_mod=rk, support=support,
                                den=denlcm, cols=Hmin + 1, rows=rows)
        print(f"  B={B}, h={h}: H_min={Hmin} (modular incremental rank {rk}), cols={Hmin+1}/{rows.shape[1]}, "
              f"exact rational weights support={support}/{Hmin+1}, max_den={denlcm}"
              + (f" factors={sp.factorint(denlcm)}" if denlcm > 1 else ""))
    check(min_data[(37, 1)]["Hmin"] == 13 and min_data[(37, 2)]["Hmin"] == 40 and
          min_data[(65, 1)]["Hmin"] == 29 and min_data[(65, 2)]["Hmin"] == 98,
          "Minimal cutoffs H_min: B=37 h1/h2 = 13/40; B=65 h1/h2 = 29/98 (B=65 matches C9-3)")
    check(min_data[(37, 1)]["den"] == 1 and min_data[(37, 2)]["den"] == 4 and
          min_data[(65, 1)]["den"] == 1 and min_data[(65, 2)]["den"] == 89,
          "Minimal-cutoff rational denominators: 1,4,1,89 (89 is a good prime for B=65)")

    trunc_cells = []

    def run_trunc(name, rows, primes, good_set, expect_ok_map=None):
        R, N = rows.shape
        print(f"\n  {name}: shape R={R}, N={N}")
        for p in primes:
            kind = "good" if p in good_set else "bad "
            ones = np.ones(R, dtype=np.int64)
            ok, c0, rp, pivcols = solve_mod_rref(rows, ones, p)
            if expect_ok_map is not None and p in expect_ok_map:
                assert ok == expect_ok_map[p], (name, p, ok)
            print(f"    p={p:2d} ({kind}): rank_p={rp}/{R}, consistent={ok}")
            trunc_cells.append(dict(name=name, p=p, kind=kind.strip(),
                                    rank=rp, R=R, ok=ok))
        return

    # B=5,h=2,H=1 zero row control
    names = ["B=5,h=2,H=1"]
    rows_b5 = hnf_rows_store[(5, 2)][:, :2]
    print(f"\n  B=5,h=2,H=1 truncated rows (orbit rows): {rows_b5.tolist()}")
    check(any(np.all(rows_b5[i] == 0) for i in range(rows_b5.shape[0])),
          "B=5,h=2,H=1 has a zero orbit row; dual e_zero has coefficient sum 1 != 0")
    run_trunc("B=5,h=2,H=1", rows_b5, [3, 7, 2, 5], {3, 7},
              expect_ok_map={3: False, 7: False, 2: False, 5: False})

    # B=17,h=3,H=31 (C9-3 minimal cutoff; H=1156 paper)
    rows_b17_full = hnf_rows_store[(17, 3)]
    rows_b17_31 = rows_b17_full[:, :32]
    sol31 = exact_rational_solve(rows_b17_31)
    assert sol31 is not None
    print(f"\n  B=17,h=3,H=31 minimal cutoff exact weights: support={sol31[1]}/32, "
          f"max_den={sol31[2]} = {sp.factorint(sol31[2])}")
    check(sol31[2] == 48, "B=17,h=3,H=31 rational weights max denominator 48=2^4*3")
    run_trunc("B=17,h=3,H=31", rows_b17_31, [3, 5, 7, 11, 13, 2, 17],
              {3, 5, 7, 11, 13},
              expect_ok_map={3: False, 2: True, 5: True, 7: True, 11: True, 13: True, 17: True})
    # identify good-prime truncated counterexample at p=3
    assert any(c["name"] == "B=17,h=3,H=31" and c["p"] == 3 and c["kind"] == "good" and not c["ok"]
               for c in trunc_cells)
    check(True, "CERTIFIED TRUNCATED GOOD-PRIME COUNTEREXAMPLE: B=17,h=3,H=31,p=3 (rank 31, aug 32)")
    check(any(c["name"] == "B=17,h=3,H=31" and c["p"] == 2 and c["kind"] == "bad" and c["ok"]
              for c in trunc_cells),
          "B=17,h=3,H=31,p=2: mod-2 consistent despite non-2-integral rational weights")

    # B=37,h=2,H=40 minimal cutoff (H=3650 paper)
    names_b37 = ["B=37,h=2,H=40"]
    Bv, reps, sizes, multis, msizes, rows_b37_40 = build_rows_direct(6, 2, 40)
    sol_b37_40 = exact_rational_solve(rows_b37_40)
    print(f"\n  B=37,h=2,H=40 minimal cutoff exact weights: support={sol_b37_40[1]}/41, "
          f"max_den={sol_b37_40[2]}")
    check(sol_b37_40[2] == 4, "B=37,h=2,H=40 rational weights max denominator 4")
    run_trunc("B=37,h=2,H=40", rows_b37_40, [3, 5, 7, 11, 2, 37],
              {3, 5, 7, 11},
              expect_ok_map={3: True, 5: True, 7: True, 11: True, 2: False, 37: True})

    # B=65,h=2,H=98 minimal cutoff (H=11266 paper) and H=97
    Bv, reps, sizes, multis, msizes, rows_b65_120 = build_rows_direct(8, 2, 120)
    rows_b65_98 = rows_b65_120[:, :99]
    rows_b65_97 = rows_b65_120[:, :98]
    sol_b65_98 = exact_rational_solve(rows_b65_98)
    print(f"\n  B=65,h=2,H=98 minimal cutoff exact weights: support={sol_b65_98[1]}/99, "
          f"max_den={sol_b65_98[2]} = {sp.factorint(sol_b65_98[2])}")
    check(sol_b65_98[2] == 89, "B=65,h=2,H=98 rational weights max denominator 89")
    run_trunc("B=65,h=2,H=98", rows_b65_98, [3, 7, 11, 17, 89, 2, 5, 13],
              {3, 7, 11, 17, 89},
              expect_ok_map={3: True, 7: True, 11: True, 17: True, 89: False, 2: True, 5: True, 13: True})
    assert any(c["name"] == "B=65,h=2,H=98" and c["p"] == 89 and c["kind"] == "good" and not c["ok"]
               for c in trunc_cells)
    check(True, "CERTIFIED TRUNCATED GOOD-PRIME COUNTEREXAMPLE: B=65,h=2,H=98,p=89 (rank 98, aug 99)")
    run_trunc("B=65,h=2,H=97", rows_b65_97, [3, 7, 89, 2, 5, 13],
              {3, 7, 89},
              expect_ok_map={3: False, 7: False, 89: False, 2: False, 5: False, 13: False})

    # -----------------------------------------------------------------------
    print("\n" + "-" * 78)
    print("PART 5. ARTIFICIAL NONSATURATED CONTROLS AND p-ADIC LIFTING TESTS")
    print("-" * 78)
    # (a) Mod-p inconsistent despite Q-solvability: [[p,0],[0,1]], target ones
    for p in [3, 5]:
        Aart = np.array([[p, 0], [0, 1]], dtype=np.int64)
        ones = np.ones(2, dtype=np.int64)
        ok, c0, rA, piv = solve_mod_rref(Aart, ones, p)
        _, _, rAug, _ = solve_mod_rref(
            np.hstack([Aart, ones.reshape(2, 1)]), np.zeros(2, dtype=np.int64), p)
        print(f"  artificial [[p,0],[0,1]], p={p}: Q-solvable c=(1/p,1); mod p rank={rA}, "
              f"rank[A|1]={rAug}, A c=1 solvable={ok}; left-null relation e1 has sum 1 != 0")
        check((not ok) and rAug > rA,
              f"artificial [[{p},0],[0,1]]: mod-p relation sum nonzero => no F_p solution")

    # (b) Mod-p consistent and S_p holds, Q-solvable, but NOT Z_(p)-solvable:
    #     [[p,1],[p,1+p]], target ones; det=p^2; unique c=(1/p,0).
    for p in [3, 5]:
        Aart = np.array([[p, 1], [p, 1 + p]], dtype=np.int64)
        ones = np.ones(2, dtype=np.int64)
        ok, c0, rp, piv = solve_mod_rref(Aart, ones, p)
        c_mod_ok = ok and bool(np.all((Aart @ c0 - ones) % p == 0))
        # left null mod p
        rmod, Uz = left_null_mod_tracked(Aart, p)
        sums_zero = all(int(row.sum()) % p == 0 for row in Uz)
        det = int(round(np.linalg.det(Aart.astype(float)))) if False else int(sp.Matrix(Aart.tolist()).det())
        print(f"  artificial [[p,1],[p,1+p]], p={p}: det={det}=p^2; mod p rank={rmod}, "
              f"A c=1 solvable mod p={c_mod_ok}; left-null sums 0 mod p={sums_zero}; "
              f"unique Q solution c=(1/{p},0)")
        check(c_mod_ok and sums_zero and det == p * p,
              f"artificial [[{p},1],[{p},{p+1}]]: mod-p S_p holds and F_p solvable")
        for K in [2, 3]:
            okK, vals, reason = padic_solve_mod(Aart, ones, p, K)
            print(f"    solve mod p^{K}={p**K}: ok={okK}, pivot valuations={vals}, reason={reason}")
            if K == 2:
                check(not okK,
                      f"artificial [[{p},1],[{p},{p+1}]]: fails mod p^2 => not Z_(p)-solvable")
        # exact rational unique solution check
        weights, support, den = exact_rational_solve(Aart)
        check(weights == [Fraction(1, p), Fraction(0)],
              f"artificial [[{p},1],[{p},{p+1}]]: unique rational solution is (1/{p},0), not p-integral")

    # (c) Lifting tests on shell truncated systems and paper controls at p=2
    print("\n  Shell p-adic lifting at p=2:")
    for label, rows in [("B=17,h=3,H=31", rows_b17_31),
                        ("B=17,h=3,H=1156(paper)", rows_b17_full)]:
        ones = np.ones(rows.shape[0], dtype=np.int64)
        for K in [1, 2]:
            okK, vals, reason = padic_solve_mod(rows, ones, 2, K)
            print(f"    {label}, mod 2^{K}={2**K}: ok={okK}, pivots={len(vals)}, "
                  f"nonzero_vals={sum(1 for v in vals if v>0)}, reason={reason}")
            if label.endswith("H=31") and K == 2:
                check(not okK,
                      "B=17,h=3,H=31,p=2: mod-2 consistent but fails mod 4 => not Z_(2)-solvable")
            if "paper" in label and K == 2:
                check(okK,
                      "B=17,h=3,H=1156,p=2: mod-4 solvable (integer HNF solution exists)")

    # -----------------------------------------------------------------------
    print("\n" + "-" * 78)
    print("PART 6. SUMMARY AND STOPPING-RULE TALLY")
    print("-" * 78)
    good_paper = [c for c in paper_mod_cells if c["kind"] == "good"]
    bad_paper = [c for c in paper_mod_cells if c["kind"] == "bad"]
    good_trunc_fail = [c for c in trunc_cells if c["kind"] == "good" and not c["ok"]]
    bad_trunc_fail = [c for c in trunc_cells if c["kind"] == "bad" and not c["ok"]]
    print(f"  Exact HNF paper systems with integer solution (all primes): {len(hnf_systems)}; "
          f"exact left-null rank-certified paper systems: {len(exact_rank_cert)}")
    print(f"  Paper-cutoff modular cells: {len(paper_mod_cells)} = {len(good_paper)} good + "
          f"{len(bad_paper)} bad; inconsistencies: "
          f"{sum(not c['ok'] for c in good_paper)} good / {sum(not c['ok'] for c in bad_paper)} bad")
    print(f"  Truncated modular cells: {len(trunc_cells)} = "
          f"{sum(1 for c in trunc_cells if c['kind']=='good')} good + "
          f"{sum(1 for c in trunc_cells if c['kind']=='bad')} bad; inconsistencies: "
          f"{len(good_trunc_fail)} good / {len(bad_trunc_fail)} bad")
    print("  Truncated good-prime counterexamples to S_p (coefficient sum != 0 mod p):")
    for c in good_trunc_fail:
        print(f"    {c['name']} at good p={c['p']}: rank={c['rank']}/{c['R']} (inconsistent)")
    print("  Paper-cutoff good-prime counterexamples to S_p: 0 on this grid")
    print("  Certified paper-cutoff good-prime p-local obstructions: 0 on this grid")
    print("  p-adic gap witness: artificial [[p,1],[p,1+p]] satisfies S_p and mod-p")
    print("    solvability, is Q-solvable, but fails mod p^2; truncated B=17 h=3 H=31")
    print("    at (bad) p=2 is mod-2 solvable but fails mod 4.")
    print("  C11-02 stopping rule: stop any cutoff-independent universal claim at")
    print("    truncated good-prime counterexamples; retain paper-cutoff restricted")
    print("    statement (mod-p only; p-local needs saturation/explicit lift).")
    print(f"\n  TOTAL ASSERTIONS: {CHECKS} passed, {FAILS} failed")
    print(f"  TOTAL RUNTIME: {elapsed():.2f} s")
    print("=" * 78)
    return 0 if FAILS == 0 else 1

if __name__ == "__main__":
    sys.exit(main())
