#!/usr/bin/env python3
"""
replica_exchange_toy.py

Exact tiny study of exact conditional sampling through replica exchange
(Codex fifth advisory, Priority 10, common accounting Sec.3).

Deterministic.  No existing workspace file is modified.  All state spaces are
small enough for exact dense stationary-distribution, detailed-balance,
spectral-gap, conductance and hitting-time calculations; every diagnostic is
reported exactly or with explicit numerical residuals.

Two energy families are implemented:
  (1) scalar-only coordinate-bit mismatch on prime-order elliptic toys
      (T101, T211 and smaller prime-order toys);
  (2) witness-space arithmetic-constraint violation energy on tiny modular
      Horner circuits (F5_3, F5_5, F3_7).
Controls:
  - random permutations of the public codeword assignment (same codebook and
    target-frequency histograms);
  - planted decomposable forward-permutation encodings (positive control).
"""
import sys
import time
import math
import numpy as np

T0 = time.perf_counter()


# ----------------------------------------------------------------------------
# deterministic RNG (xorshift64; no OS entropy, no random module)
# ----------------------------------------------------------------------------

MASK64 = (1 << 64) - 1


class RNG:
    def __init__(self, seed):
        s = (seed ^ 0x9E3779B97F4A7C15) & MASK64
        if s == 0:
            s = 0xD1B54A32D192ED03
        self.s = s

    def next_u64(self):
        x = self.s
        x ^= (x << 13) & MASK64
        x ^= x >> 7
        x ^= (x << 17) & MASK64
        self.s = x & MASK64
        return self.s

    def below(self, n):
        return self.next_u64() % n


def random_permutation(rng, n):
    p = list(range(n))
    for i in range(n - 1, 0, -1):
        j = rng.below(i + 1)
        p[i], p[j] = p[j], p[i]
    return p


# ----------------------------------------------------------------------------
# number theory / elliptic curve toys
# ----------------------------------------------------------------------------

def is_prime(x):
    if x < 2:
        return False
    d = 2
    while d * d <= x:
        if x % d == 0:
            return False
        d += 1
    return True


def ceil_log2(x):
    return (x - 1).bit_length()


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
        lam = ((3 * x1 * x1 + a) * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, p, a):
    R = None
    A = P
    while k:
        if k & 1:
            R = ec_add(R, A, p, a)
        A = ec_add(A, A, p, a)
        k >>= 1
    return R


def point_count(p, a, b):
    cnt = 1
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        for y in range(p):
            if (y * y) % p == rhs:
                cnt += 1
    return cnt


def build_orbit(p, a, n, G):
    pts = [None] * n
    cur = G
    for k in range(1, n):
        pts[k] = cur
        cur = ec_add(cur, G, p, a)
    assert cur is None
    return pts


FIXTURES = [
    dict(name="F5_3",  p=5,   a=4,   b=2,   n=3,   G=(3, 1)),
    dict(name="F5_5",  p=5,   a=3,   b=2,   n=5,   G=(1, 1)),
    dict(name="F3_7",  p=3,   a=2,   b=1,   n=7,   G=(0, 1)),
    dict(name="T11",   p=11,  a=1,   b=5,   n=11,  G=(0, 4)),
    dict(name="T13",   p=13,  a=1,   b=6,   n=13,  G=(2, 4)),
    dict(name="T17",   p=17,  a=1,   b=3,   n=17,  G=(2, 8)),
    dict(name="T23",   p=23,  a=5,   b=3,   n=23,  G=(0, 7)),
    dict(name="T101",  p=101, a=59,  b=6,   n=107, G=(78, 4)),
    dict(name="T211",  p=211, a=166, b=158, n=227, G=(155, 121)),
]


def validate_fixture(fx):
    p, a, b, n, G = fx["p"], fx["a"], fx["b"], fx["n"], fx["G"]
    assert is_prime(p) and is_prime(n)
    assert (4 * a * a * a + 27 * b * b) % p != 0
    gx, gy = G
    assert (gy * gy - (gx * gx * gx + a * gx + b)) % p == 0
    assert ec_mul(n, G, p, a) is None
    assert point_count(p, a, b) == n


def elliptic_encoding(fx, pts):
    """Public injective encoding B(s): x bits (MSB-first; O encoded x=p) + y parity."""
    p = fx["p"]
    wx = ceil_log2(p + 1)
    enc = []
    for P in pts:
        if P is None:
            xv, yb = p, 0
        else:
            xv, yb = P[0], P[1] & 1
        bits = tuple(((xv >> (wx - 1 - i)) & 1) for i in range(wx)) + (yb,)
        enc.append(bits)
    m = wx + 1
    assert len(set(enc)) == len(pts)
    return enc, m


def planted_encoding(n, m):
    sb = ceil_log2(n)
    if sb > m:
        raise ValueError("planted encoding width insufficient")
    enc = []
    for s in range(n):
        bits = tuple(((s >> (sb - 1 - i)) & 1) for i in range(sb)) + (0,) * (m - sb)
        enc.append(bits)
    assert len(set(enc)) == n
    return enc


def target_scalars(n):
    vals = []
    for v in ((2 * n) // 3, (n - 1) // 3, 1, n - 1):
        if 1 <= v <= n - 1 and v not in vals:
            vals.append(v)
        if len(vals) >= 2:
            break
    return vals


# ----------------------------------------------------------------------------
# chain construction and exact diagnostics
# ----------------------------------------------------------------------------

def make_scalar_q(n, eps=0.05):
    """Symmetric proposal on Z_n: (1-eps)*[1/2 +-1 mod n, 1/2 scalar-bit flip]
    + eps*uniform over all n states (including self)."""
    q = np.zeros((n, n), dtype=float)
    b = max(1, ceil_log2(n))
    for s in range(n):
        off = {}
        # +1 / -1 random walk (total local weight 1/2, each 1/4)
        for t in ((s + 1) % n, (s - 1) % n):
            if t != s:
                off[t] = off.get(t, 0.0) + 0.25
        # scalar-bit flip (total local weight 1/2)
        for i in range(b):
            t = s ^ (1 << i)
            if t < n and t != s:
                off[t] = off.get(t, 0.0) + 0.5 / b
        offsum = sum(off.values())
        local_self = 1.0 - offsum
        for t, v in off.items():
            q[s, t] += (1.0 - eps) * v
        q[s, s] += (1.0 - eps) * local_self
        q[s, :] += eps / n
    assert np.max(np.abs(q - q.T)) < 1e-15
    assert np.max(np.abs(q.sum(axis=1) - 1.0)) < 1e-14
    return q


def build_metropolis(q, pi):
    """MH kernel for symmetric proposal q and strictly positive pi (vector)."""
    pi = np.asarray(pi, dtype=float)
    ratio = pi[None, :] / pi[:, None]
    P = q * np.minimum(1.0, ratio)
    # diagonal is all remaining probability (includes self proposals/rejections)
    for i in range(len(pi)):
        P[i, i] = 0.0
        P[i, i] = 1.0 - P[i].sum()
    return P


def db_stationary_residuals(P, pi):
    pi = np.asarray(pi, dtype=float)
    flux = pi[:, None] * P
    db = float(np.max(np.abs(flux - flux.T)))
    stat = float(np.max(np.abs(pi @ P - pi)))
    return db, stat


def spectral_gap(P, pi):
    n = len(pi)
    if n <= 1:
        return 1.0, 1.0
    sq = np.sqrt(pi)
    S = sq[:, None] * P / sq[None, :]
    asym = float(np.max(np.abs(S - S.T)))
    S = 0.5 * (S + S.T)
    ev = np.linalg.eigvalsh(S)
    lam2 = float(ev[-2])
    gap = max(0.0, 1.0 - lam2)
    return gap, lam2, asym


def conductance_exact(P, pi):
    """Exact conductance min_{0<pi(A)<=1/2} Q(A,A^c)/pi(A) by subset enumeration."""
    n = len(pi)
    if n <= 1:
        return 1.0
    best = 1.0
    lim = 1 << n
    for mask in range(1, lim - 1):
        idx = [i for i in range(n) if (mask >> i) & 1]
        piA = float(pi[idx].sum())
        if piA > 0.5 + 1e-12:
            continue
        sub = P[np.ix_(idx, idx)]
        cut = float((pi[idx] * (1.0 - sub.sum(axis=1))).sum())
        val = cut / piA
        if val < best:
            best = val
    return best


def hitting_time(P, target_indices, pi=None):
    """Exact expected hitting time to target set; returns mean over pi (or uniform),
    max, and linear-system residual."""
    n = len(P)
    target = np.zeros(n, dtype=bool)
    for i in target_indices:
        target[i] = True
    comp = np.where(~target)[0]
    if len(comp) == 0:
        h = np.zeros(n)
        mean = 0.0
        return mean, 0.0, 0.0
    M = np.eye(len(comp)) - P[np.ix_(comp, comp)]
    rhs = np.ones(len(comp))
    sol = np.linalg.solve(M, rhs)
    resid = float(np.max(np.abs(M @ sol - rhs)))
    h = np.zeros(n)
    h[comp] = sol
    if pi is None:
        mean = float(h.mean())
    else:
        mean = float(np.dot(np.asarray(pi, float), h))
    return mean, float(h.max()), resid


def expected_swap_accept(pi, pj):
    a = pi[:, None] * pj[None, :]
    b = pi[None, :] * pj[:, None]
    return float(np.minimum(a, b).sum())


def overlap_stats(pi, pj):
    bc = float(np.sqrt(pi * pj).sum())
    ov = float(np.minimum(pi, pj).sum())
    tv = 0.5 * float(np.abs(pi - pj).sum())
    return bc, ov, tv


def exchange_flux_residual(pi, pj):
    """Check detailed balance of the pair exchange kernel on all pairs."""
    a = pi[:, None] * pj[None, :]
    b = pi[None, :] * pj[:, None]
    acc = np.minimum(1.0, b / a)
    flux = a * acc
    rev = b * np.minimum(1.0, a / b)
    return float(np.max(np.abs(flux - rev)))


# ----------------------------------------------------------------------------
# scalar families
# ----------------------------------------------------------------------------

def hard_prefix_sets(enc, cQ):
    n = len(enc)
    m = len(cQ)
    sets = []
    for j in range(m + 1):
        S = [s for s in range(n) if enc[s][:j] == cQ[:j]]
        sets.append(S)
    return sets


def scalar_hard_metrics(q, enc, cQ, n, do_conductance):
    m = len(cQ)
    sets = hard_prefix_sets(enc, cQ)
    rows = []
    worst_db = 0.0
    worst_stat = 0.0
    worst_asym = 0.0
    worst_resid = 0.0
    for j in range(m + 1):
        S = sets[j]
        sz = len(S)
        if sz == 1:
            gap = 1.0
            lam2 = 1.0
            asym = 0.0
            db = stat = 0.0
            phi = 1.0
            Hmean = Hmax = resid = 0.0
            if j < m:
                # target S_{j+1} is same singleton; hitting time is 0
                pass
        else:
            ix = np.array(S, dtype=int)
            qS = q[np.ix_(ix, ix)]
            pi = np.full(sz, 1.0 / sz)
            P = build_metropolis(qS, pi)
            db, stat = db_stationary_residuals(P, pi)
            gap, lam2, asym = spectral_gap(P, pi)
            phi = conductance_exact(P, pi) if do_conductance else float("nan")
            if j < m:
                Snext = sets[j + 1]
                pos = {s: i for i, s in enumerate(S)}
                tidx = [pos[t] for t in Snext]
                Hmean, Hmax, resid = hitting_time(P, tidx, pi)
            else:
                Hmean = Hmax = resid = 0.0
        if do_conductance:
            assert gap / 2.0 - 1e-9 <= phi <= math.sqrt(2.0 * gap) + 1e-9
        worst_db = max(worst_db, db)
        worst_stat = max(worst_stat, stat)
        worst_asym = max(worst_asym, asym)
        worst_resid = max(worst_resid, resid)
        if j < m and sz > 1:
            swap = len(sets[j + 1]) / sz
        else:
            swap = 1.0
        rows.append(dict(j=j, size=sz, gap=gap, lam2=lam2, phi=phi,
                         Hmean=Hmean, Hmax=Hmax, swap=swap))
    return dict(rows=rows, sets=sets, worst_db=worst_db,
                worst_stat=worst_stat, worst_asym=worst_asym,
                worst_resid=worst_resid)


def scalar_soft_metrics(q, enc, cQ, n, lam, do_conductance):
    m = len(cQ)
    E = np.zeros((m + 1, n), dtype=int)
    target = None
    for s in range(n):
        d = [1 if enc[s][i] != cQ[i] else 0 for i in range(m)]
        cum = 0
        E[0, s] = 0
        for j in range(1, m + 1):
            cum += d[j - 1]
            E[j, s] = cum
        if cum == 0:
            target = s
    assert target is not None
    # zero-set of E_m should be exactly the target (injective encoding)
    assert int(np.sum(E[m] == 0)) == 1
    rows = []
    worst_db = worst_stat = worst_asym = worst_resid = 0.0
    success = float("nan")
    for j in range(m + 1):
        w = np.exp(-lam * E[j])
        pi = w / w.sum()
        P = build_metropolis(q, pi)
        db, stat = db_stationary_residuals(P, pi)
        gap, lam2, asym = spectral_gap(P, pi)
        phi = conductance_exact(P, pi) if do_conductance else float("nan")
        if do_conductance:
            assert gap / 2.0 - 1e-9 <= phi <= math.sqrt(2.0 * gap) + 1e-9
        if j < m:
            tgt = np.where(E[j + 1] == 0)[0]
        else:
            tgt = np.array([target])
            success = float(pi[target])
        Hmean, Hmax, resid = hitting_time(P, tgt, pi)
        worst_db = max(worst_db, db)
        worst_stat = max(worst_stat, stat)
        worst_asym = max(worst_asym, asym)
        worst_resid = max(worst_resid, resid)
        rows.append(dict(j=j, R=float(np.sum(E[j] == 0)), gap=gap,
                         lam2=lam2, phi=phi, Hmean=Hmean, Hmax=Hmax,
                         success=float(pi[target])))
    swaps = []
    overlaps = []
    for j in range(m):
        wj = np.exp(-lam * E[j])
        wj1 = np.exp(-lam * E[j + 1])
        pj = wj / wj.sum()
        pj1 = wj1 / wj1.sum()
        swaps.append(expected_swap_accept(pj, pj1))
        overlaps.append(overlap_stats(pj, pj1))
    flux_res = 0.0
    for j in range(m):
        wj = np.exp(-lam * E[j])
        wj1 = np.exp(-lam * E[j + 1])
        pj = wj / wj.sum()
        pj1 = wj1 / wj1.sum()
        flux_res = max(flux_res, exchange_flux_residual(pj, pj1))
    return dict(rows=rows, target=target, success=success, swaps=swaps,
                overlaps=overlaps, energy_hist=[tuple(np.bincount(E[j]).tolist()) for j in range(m + 1)],
                worst_db=worst_db, worst_stat=worst_stat,
                worst_asym=worst_asym, worst_resid=worst_resid,
                flux_res=flux_res)


# ----------------------------------------------------------------------------
# witness family: modular Horner circuit tokens
# ----------------------------------------------------------------------------

def witness_state_table(n, b):
    """States (bits_mask b bits, tokens r1..r_{b-1} in Z_n).
    Returns states list, index map, scalar_output t(w), arithmetic violations A(w)."""
    if b < 2:
        raise ValueError("need b>=2")
    ntok = b - 1
    states = []
    index = {}
    # enumerate tokens in Z_n, bits in 0..2^b-1
    def rec_tokens(prefix):
        if len(prefix) == ntok:
            for bm in range(1 << b):
                st = (bm, tuple(prefix))
                index[st] = len(states)
                states.append(st)
            return
        for v in range(n):
            rec_tokens(prefix + [v])
    rec_tokens([])
    A = np.zeros(len(states), dtype=int)
    tval = np.zeros(len(states), dtype=int)
    bit_of = np.zeros((len(states), b), dtype=int)
    for si, (bm, toks) in enumerate(states):
        for i in range(b):
            bit_of[si, i] = (bm >> i) & 1
        s_int = bm
        r = list(toks)
        viol = 0
        rprev = 0
        for k in range(1, b + 1):
            bit = bit_of[si, b - k]
            expected = (2 * rprev + bit) % n
            if k <= b - 1:
                actual = r[k - 1]
                if actual != expected:
                    viol += 1
                rprev = actual
            else:
                rprev = expected
        invalid = 1 if s_int >= n else 0
        A[si] = viol + invalid
        tval[si] = rprev
    return states, index, tval, A, bit_of


def make_witness_q(states, index, n, b, eps=0.05):
    N = len(states)
    ntok = b - 1
    q = np.zeros((N, N), dtype=float)
    # global jump component
    q[:, :] = eps / N
    for i, (bm, toks) in enumerate(states):
        off = {}
        # bit flip: total local weight 1/2
        for k in range(b):
            nb = bm ^ (1 << k)
            st2 = (nb, toks)
            j = index[st2]
            if j != i:
                off[j] = off.get(j, 0.0) + 0.5 / b
        # single token resample uniformly in Z_n: total local weight 1/2
        for k in range(ntok):
            for v in range(n):
                if v == toks[k]:
                    continue
                nt = list(toks)
                nt[k] = v
                st2 = (bm, tuple(nt))
                j = index[st2]
                if j != i:
                    off[j] = off.get(j, 0.0) + (0.5 / ntok) / n
        offsum = sum(off.values())
        local_self = 1.0 - offsum
        for j, v in off.items():
            q[i, j] += (1.0 - eps) * v
        q[i, i] += (1.0 - eps) * local_self
    assert np.max(np.abs(q - q.T)) < 1e-15
    assert np.max(np.abs(q.sum(axis=1) - 1.0)) < 1e-14
    return q


def witness_metrics(q, states, index, tval, A, bit_of, enc, cQ, n, b, lam, do_conductance, target_k=None):
    m = len(cQ)
    N = len(states)
    E = np.zeros((m + 1, N), dtype=int)
    # coordinate mismatches of B(tval(w)) against cQ
    for si in range(N):
        codeword = enc[int(tval[si])]
        d = 0
        for j in range(m):
            if codeword[j] != cQ[j]:
                d += 1
            E[j + 1, si] = A[si] + d
        E[0, si] = A[si]
    zero_idx = np.where(E[m] == 0)[0]
    assert len(zero_idx) == 1
    # unique zero-energy witness belongs to the unique scalar whose codeword is cQ
    tscal = [s for s in range(n) if tuple(enc[s]) == tuple(cQ)]
    assert len(tscal) == 1
    target_scalar = tscal[0]
    kbits = [(target_scalar >> i) & 1 for i in range(b)]
    expected_toks = []
    rprev = 0
    for k in range(1, b):
        bit = kbits[b - k]
        rprev = (2 * rprev + bit) % n
        expected_toks.append(rprev)
    zero_state = (target_scalar, tuple(expected_toks))
    assert index[zero_state] == int(zero_idx[0])
    rows = []
    worst_db = worst_stat = worst_asym = worst_resid = 0.0
    flux_res = 0.0
    for j in range(m + 1):
        w = np.exp(-lam * E[j])
        pi = w / w.sum()
        P = build_metropolis(q, pi)
        db, stat = db_stationary_residuals(P, pi)
        gap, lam2, asym = spectral_gap(P, pi)
        phi = conductance_exact(P, pi) if do_conductance else float("nan")
        if do_conductance:
            assert gap / 2.0 - 1e-9 <= phi <= math.sqrt(2.0 * gap) + 1e-9
        if j < m:
            tgt = np.where(E[j + 1] == 0)[0]
        else:
            tgt = zero_idx
        Hmean, Hmax, resid = hitting_time(P, tgt, pi)
        worst_db = max(worst_db, db)
        worst_stat = max(worst_stat, stat)
        worst_asym = max(worst_asym, asym)
        worst_resid = max(worst_resid, resid)
        rows.append(dict(j=j, R=float(np.sum(E[j] == 0)), gap=gap,
                         lam2=lam2, phi=phi, Hmean=Hmean, Hmax=Hmax,
                         success=float(pi[zero_idx[0]])))
    swaps = []
    overlaps = []
    for j in range(m):
        wj = np.exp(-lam * E[j])
        wj1 = np.exp(-lam * E[j + 1])
        pj = wj / wj.sum()
        pj1 = wj1 / wj1.sum()
        swaps.append(expected_swap_accept(pj, pj1))
        overlaps.append(overlap_stats(pj, pj1))
        flux_res = max(flux_res, exchange_flux_residual(pj, pj1))
    return dict(rows=rows, success=float(pi[zero_idx[0]]), swaps=swaps,
                overlaps=overlaps, flux_res=flux_res,
                energy_hist=[tuple(np.bincount(E[j], minlength=(b + 2 + j)).tolist()) for j in range(m + 1)],
                worst_db=worst_db, worst_stat=worst_stat,
                worst_asym=worst_asym, worst_resid=worst_resid)


# ----------------------------------------------------------------------------
# joint replica-exchange chain (smallest toys)
# ----------------------------------------------------------------------------

def build_joint_chain(n, levels, pis, Ps, select_levels=None):
    """Full joint chain on product of state spaces for a soft Gibbs ladder.
    Step: prob 1/2 within-level update (choose level uniformly, apply P_j),
          prob 1/2 exchange (choose adjacent pair uniformly, MH swap).
    levels: list of level indices included; pis, Ps keyed by level index.
    Returns joint states list, index, matrix, stationary product."""
    L = len(levels)
    # states are tuples of length L over Z_n
    states = []
    def rec(pref):
        if len(pref) == L:
            states.append(tuple(pref))
            return
        for x in range(n):
            rec(pref + [x])
    rec([])
    index = {st: i for i, st in enumerate(states)}
    M = len(states)
    Pj = np.zeros((M, M), dtype=float)
    half = 0.5
    # within-level updates
    for i, st in enumerate(states):
        for li, lev in enumerate(levels):
            Pl = Ps[lev]
            for y in range(n):
                prob = Pl[st[li], y]
                if prob == 0.0:
                    continue
                nst = list(st)
                nst[li] = y
                j = index[tuple(nst)]
                Pj[i, j] += half * (1.0 / L) * prob
    # exchange moves
    if L >= 2:
        for i, st in enumerate(states):
            for ai in range(L - 1):
                lev_a = levels[ai]
                lev_b = levels[ai + 1]
                xa, xb = st[ai], st[ai + 1]
                pa = pis[lev_a]
                pb = pis[lev_b]
                ratio = (pa[xb] * pb[xa]) / (pa[xa] * pb[xb])
                acc = min(1.0, ratio)
                nst = list(st)
                nst[ai], nst[ai + 1] = xb, xa
                j = index[tuple(nst)]
                Pj[i, j] += half * (1.0 / (L - 1)) * acc
                Pj[i, i] += half * (1.0 / (L - 1)) * (1.0 - acc)
    # stationary product
    Pi = np.ones(M, dtype=float)
    for i, st in enumerate(states):
        pr = 1.0
        for li, lev in enumerate(levels):
            pr *= pis[lev][st[li]]
        Pi[i] = pr
    return states, index, Pj, Pi


# ----------------------------------------------------------------------------
# printing helpers
# ----------------------------------------------------------------------------

def fmt(x, nd=4):
    if isinstance(x, float):
        if math.isnan(x):
            return "nan"
        return f"{x:.{nd}f}"
    return str(x)


def summary_stats(vals):
    a = np.asarray(vals, dtype=float)
    return float(np.min(a)), float(np.median(a)), float(np.max(a))


# ----------------------------------------------------------------------------
# main
# ----------------------------------------------------------------------------

def main():
    print("replica_exchange_toy.py")
    print("Exact tiny study of exact conditional sampling through replica exchange")
    print("Codex fifth advisory Priority 10; common accounting standard Sec.3")
    print("Command: python replica_exchange_toy.py")
    print("Python:", sys.version.split()[0], " NumPy:", np.__version__)
    print("No existing workspace files modified; deterministic (xorshift64 seeds).")
    print("All are finite small-state toys; no O(n^(1/3)) or ECDLP claim.")
    print()

    # validate fixtures
    orbits = {}
    encs = {}
    ms = {}
    print("=" * 78)
    print("SECTION 0: fixture validation and public coordinate encodings")
    print("=" * 78)
    print("name    p    a    b    n   G          #E   ord(G)  wx  m  x-bits  injective")
    for fx in FIXTURES:
        validate_fixture(fx)
        pts = build_orbit(fx["p"], fx["a"], fx["n"], fx["G"])
        enc, m = elliptic_encoding(fx, pts)
        orbits[fx["name"]] = pts
        encs[fx["name"]] = enc
        ms[fx["name"]] = m
        wx = m - 1
        print(f"{fx['name']:<7} {fx['p']:>3} {fx['a']:>4} {fx['b']:>4} {fx['n']:>4} "
              f"{str(fx['G']):<10} {point_count(fx['p'], fx['a'], fx['b']):>4} "
              f"{fx['n']:>6} {wx:>3} {m:>2}  {wx:>5}    yes")
    print("Encoding B(s): x-coordinate bits MSB-first (O encoded x=p), then y parity bit.")
    print("Targets per fixture: two deterministic nonzero scalars; k is used only to form")
    print("the public Q/codeword and validate exact zero sets, NEVER in kernels/energies.")
    print()

    global_worst = dict(db=0.0, stat=0.0, asym=0.0, resid=0.0, flux=0.0)

    def upd_worst(d):
        nonlocal global_worst
        global_worst["db"] = max(global_worst["db"], d.get("worst_db", 0.0))
        global_worst["stat"] = max(global_worst["stat"], d.get("worst_stat", 0.0))
        global_worst["asym"] = max(global_worst["asym"], d.get("worst_asym", 0.0))
        global_worst["resid"] = max(global_worst["resid"], d.get("worst_resid", 0.0))
        global_worst["flux"] = max(global_worst["flux"], d.get("flux_res", 0.0))

    # ======================================================================
    # SECTION 1: scalar hard-prefix nested conditional chains
    # ======================================================================
    print("=" * 78)
    print("SECTION 1: scalar hard-prefix conditional chains (exact target at level m)")
    print("=" * 78)
    print("pi_j = uniform on S_j = {s: B_i(s)=B_i(Q), i=1..j}; S_m={k}.")
    print("Proposal q: 95% local (+-1 mod n / scalar-bit flip), 5% uniform jump.")
    print("Within-level MH rejects moves outside S_j; symmetric on S_j.")
    print("Exchange expected acceptance under product pi_j x pi_{j+1} = |S_{j+1}|/|S_j|.")
    print("Level-j hitting time H_j = E_{Unif(S_j)}[tau_{S_{j+1}}] (j<m).")
    print("Conductance exact by subset enumeration where n<=11 (marked phi);")
    print("Cheeger bounds gap/2 <= Phi <= sqrt(2 gap) checked on exact cases.")
    print()

    hard_results = {}
    hard_conductance_n_max = 11

    for fi, fx in enumerate(FIXTURES):
        name = fx["name"]
        n = fx["n"]
        m = ms[name]
        enc = encs[name]
        ks = target_scalars(n)
        R = 12 if n <= 13 else (8 if n >= 17 else 8)
        q = make_scalar_q(n)
        # instances: elliptic, random perms, planted
        random_encs = []
        for r in range(R):
            rng = RNG(0x5EED0000 + fi * 1000 + r)
            perm = random_permutation(rng, n)
            random_encs.append([enc[perm[s]] for s in range(n)])
        plant = planted_encoding(n, m)
        instance_encs = [("elliptic", enc)] + [(f"rand{r:02d}", random_encs[r]) for r in range(R)] + [("planted", plant)]

        per_instance = []
        for iname, ienc in instance_encs:
            targ_metrics = []
            for k in ks:
                cQ = plant[k] if iname == "planted" else enc[k]
                do_cond = (n <= hard_conductance_n_max) and not (name == "T11" and iname.startswith("rand") and int(iname[-2:]) >= 6)
                hm = scalar_hard_metrics(q, ienc, cQ, n, do_cond)
                upd_worst(hm)
                targ_metrics.append(hm)
            init_rej = float(np.mean([sum(n / len(S) for S in tm["sets"]) for tm in targ_metrics]))
            # aggregate across the two targets: use worst (min gap, max H, min phi)
            min_gap = min(min(r["gap"] for r in tm["rows"] if r["size"] > 1) if any(r["size"] > 1 for r in tm["rows"]) else 1.0 for tm in targ_metrics)
            max_H = max(max(r["Hmean"] for r in tm["rows"]) for tm in targ_metrics)
            mean_H = float(np.mean([np.mean([r["Hmean"] for r in tm["rows"]]) for tm in targ_metrics]))
            phis = [r["phi"] for tm in targ_metrics for r in tm["rows"] if not math.isnan(r["phi"]) and r["size"] > 1]
            min_phi = min(phis) if phis else float("nan")
            # exchange acceptance minimum over adjacent levels and targets
            swaps = [r["swap"] for tm in targ_metrics for r in tm["rows"] if r["j"] < m]
            min_swap = min(swaps) if swaps else 1.0
            per_instance.append(dict(name=iname, min_gap=min_gap, max_H=max_H,
                                     mean_H=mean_H, min_phi=min_phi,
                                     min_swap=min_swap, init_rej=init_rej,
                                     tms=targ_metrics))
        hard_results[name] = dict(per_instance=per_instance, ks=ks, m=m, n=n)

        if name in ("F5_5", "T11", "T101"):
            print(f"--- detailed per-level table: {name} (n={n}, m={m}, target k={ks[0]}) ---")
            ell = per_instance[0]
            rand_ps = per_instance[1:1 + R]
            plt = per_instance[-1]
            print("lvl size |  ell gap  ell H_j  ell phi | rand-med gap H_j phi | plant gap H_j phi | swap")
            for j in range(m + 1):
                er = ell["tms"][0]["rows"][j]
                pr = plt["tms"][0]["rows"][j]
                rr = [rp["tms"][0]["rows"][j] for rp in rand_ps]
                rg = float(np.median([x["gap"] for x in rr]))
                rh = float(np.median([x["Hmean"] for x in rr]))
                rph = [x["phi"] for x in rr if not math.isnan(x["phi"])]
                rphi = float(np.median(rph)) if rph else float("nan")
                print(f"{j:>3} {er['size']:>4} | {er['gap']:>8.4f} {er['Hmean']:>8.3f} {fmt(er['phi']):>8} | "
                      f"{rg:>8.4f} {rh:>8.3f} {fmt(rphi):>8} | {pr['gap']:>8.4f} {pr['Hmean']:>8.3f} {fmt(pr['phi']):>8} | {er['swap']:.4f}")
            print()

        # aggregate line
        ell = per_instance[0]
        plt = per_instance[-1]
        rand_ps = per_instance[1:1 + R]
        r_gaps = [rp["min_gap"] for rp in rand_ps]
        r_Hs = [rp["max_H"] for rp in rand_ps]
        r_phis = [rp["min_phi"] for rp in rand_ps if not math.isnan(rp["min_phi"])]
        better_gap = sum(1 for g in r_gaps if g > ell["min_gap"] + 1e-12)
        better_H = sum(1 for h in r_Hs if h < ell["max_H"] - 1e-12)
        print(f"AGG hard {name:<5} n={n:>3} m={m} R={R:>2} | ell: gap={ell['min_gap']:.4f} meanH={ell['mean_H']:.3f} maxH={ell['max_H']:.3f} minphi={fmt(ell['min_phi'])} | "
              f"rand med[min,max]: gap={np.median(r_gaps):.4f}[{min(r_gaps):.4f},{max(r_gaps):.4f}] maxH={np.median(r_Hs):.3f}[{min(r_Hs):.3f},{max(r_Hs):.3f}] minphi={fmt(np.median(r_phis)) if r_phis else 'nan'} | "
              f"plant gap={plt['min_gap']:.4f} maxH={plt['max_H']:.3f} | rand_better_gap={better_gap}/{R} rand_better_H={better_H}/{R}")
    print()

    # ======================================================================
    # SECTION 2: scalar soft Gibbs family
    # ======================================================================
    print("=" * 78)
    print("SECTION 2: scalar soft Gibbs family (coordinate-mismatch energy)")
    print("=" * 78)
    print("E_j(s) = number of coordinate-bit mismatches among first j bits of B(s) vs B(Q).")
    print("pi_j(s) = exp(-lambda E_j(s))/Z_j, lambda=ln 2 (exact weights 2^{-E_j}).")
    print("Terminal level m: zero set is {k}; s = pi_m(k) is exact success probability")
    print("for rejection/conditioning on E_m=0 (cost /s).  Exact conditional is lambda->inf.")
    print("All states positive: same irreducible MH kernel with symmetric q preserves pi_j.")
    print("Overlap diagnostics: BC=Bhattacharyya, ov=sum min, TV=total variation,")
    print("swap=expected exchange acceptance under product pi_j x pi_{j+1}.")
    print()

    soft_results = {}
    lam = math.log(2.0)
    soft_conductance_n_max = 11

    for fi, fx in enumerate(FIXTURES):
        name = fx["name"]
        n = fx["n"]
        m = ms[name]
        enc = encs[name]
        ks = target_scalars(n)
        R = 12 if n <= 13 else 8
        q = make_scalar_q(n)
        random_encs = []
        for r in range(R):
            rng = RNG(0x5EED1000 + fi * 1000 + r)
            perm = random_permutation(rng, n)
            random_encs.append([enc[perm[s]] for s in range(n)])
        plant = planted_encoding(n, m)
        instance_encs = [("elliptic", enc)] + [(f"rand{r:02d}", random_encs[r]) for r in range(R)] + [("planted", plant)]

        per_instance = []
        for iname, ienc in instance_encs:
            tms = []
            for k in ks:
                cQ = plant[k] if iname == "planted" else enc[k]
                do_cond = (n <= soft_conductance_n_max) and not (name == "T11" and iname.startswith("rand") and int(iname[-2:]) >= 4)
                sm = scalar_soft_metrics(q, ienc, cQ, n, lam, do_cond)
                upd_worst(sm)
                tms.append(sm)
            min_gap = min(min(r["gap"] for r in tm["rows"]) for tm in tms)
            max_H = max(max(r["Hmean"] for r in tm["rows"]) for tm in tms)
            mean_H = float(np.mean([np.mean([r["Hmean"] for r in tm["rows"]]) for tm in tms]))
            phis = [r["phi"] for tm in tms for r in tm["rows"] if not math.isnan(r["phi"])]
            min_phi = min(phis) if phis else float("nan")
            mean_swap = float(np.mean([np.mean(tm["swaps"]) for tm in tms]))
            min_swap = min(min(tm["swaps"]) for tm in tms)
            s_val = float(np.mean([tm["success"] for tm in tms]))
            min_s = min(tm["success"] for tm in tms)
            per_instance.append(dict(name=iname, min_gap=min_gap, max_H=max_H,
                                     mean_H=mean_H, min_phi=min_phi,
                                     mean_swap=mean_swap, min_swap=min_swap,
                                     s=s_val, min_s=min_s, tms=tms))
        soft_results[name] = dict(per_instance=per_instance, ks=ks, m=m, n=n, R=R)

        if name in ("F5_5", "T11", "T101"):
            print(f"--- detailed per-level table: {name} (n={n}, m={m}, target k={ks[0]}, lambda=ln2) ---")
            ell = per_instance[0]
            rand_ps = per_instance[1:1 + R]
            plt = per_instance[-1]
            print("lvl  R0 | ell gap  ell H_j  ell phi succ | rand-med gap H_j | plant gap H_j succ | swap BC ov TV")
            for j in range(m + 1):
                er = ell["tms"][0]["rows"][j]
                pr = plt["tms"][0]["rows"][j]
                rr = [rp["tms"][0]["rows"][j] for rp in rand_ps]
                rg = float(np.median([x["gap"] for x in rr]))
                rh = float(np.median([x["Hmean"] for x in rr]))
                sw = ell["tms"][0]["swaps"][j] if j < m else float("nan")
                if j < m:
                    bc, ov, tv = ell["tms"][0]["overlaps"][j]
                else:
                    bc = ov = tv = float("nan")
                print(f"{j:>3} {int(er['R']):>4} | {er['gap']:>8.4f} {er['Hmean']:>8.3f} {fmt(er['phi']):>8} {er['success']:.4f} | "
                      f"{rg:>8.4f} {rh:>8.3f} | {pr['gap']:>8.4f} {pr['Hmean']:>8.3f} {pr['success']:.4f} | "
                      f"{fmt(sw)} {fmt(bc)} {fmt(ov)} {fmt(tv)}")
            print()

        ell = per_instance[0]
        plt = per_instance[-1]
        rand_ps = per_instance[1:1 + R]
        r_gaps = [rp["min_gap"] for rp in rand_ps]
        r_Hs = [rp["max_H"] for rp in rand_ps]
        r_phis = [rp["min_phi"] for rp in rand_ps if not math.isnan(rp["min_phi"])]
        r_swaps = [rp["min_swap"] for rp in rand_ps]
        better_gap = sum(1 for g in r_gaps if g > ell["min_gap"] + 1e-12)
        better_H = sum(1 for h in r_Hs if h < ell["max_H"] - 1e-12)
        # exact same-target energy-histogram identity check across random permutations
        hist_ok = True
        for ti in range(len(ks)):
            he = ell["tms"][ti]["energy_hist"]
            for rp in rand_ps:
                if rp["tms"][ti]["energy_hist"] != he:
                    hist_ok = False
        print(f"AGG soft {name:<5} n={n:>3} m={m} R={R:>2} | ell: gap={ell['min_gap']:.4f} meanH={ell['mean_H']:.3f} maxH={ell['max_H']:.3f} minphi={fmt(ell['min_phi'])} s={ell['s']:.4f} swap_mean={ell['mean_swap']:.4f} | "
              f"rand med: gap={np.median(r_gaps):.4f}[{min(r_gaps):.4f},{max(r_gaps):.4f}] maxH={np.median(r_Hs):.3f}[{min(r_Hs):.3f},{max(r_Hs):.3f}] minphi={fmt(np.median(r_phis)) if r_phis else 'nan'} swap={np.median(r_swaps):.4f} | "
              f"plant gap={plt['min_gap']:.4f} maxH={plt['max_H']:.3f} s={plt['s']:.4f} | rand_better_gap={better_gap}/{R} rand_better_H={better_H}/{R} hist_eq={hist_ok}")
    print()

    # ======================================================================
    # SECTION 3: witness-space arithmetic-constraint Gibbs chains
    # ======================================================================
    print("=" * 78)
    print("SECTION 3: witness-space arithmetic-constraint Gibbs chains")
    print("=" * 78)
    print("Witness w=(scalar bits b_i, intermediate Horner tokens r_1..r_{b-1} in Z_n).")
    print("A(w)=violated Horner constraints (r_k != 2r_{k-1}+bit mod n) + invalid bit value >=n.")
    print("t(w)=final computed scalar; E_j(w)=A(w)+prefix coordinate mismatches of B(t(w)),")
    print("levels j=0..m; zero set E_m=0 is the unique consistent witness for Q.")
    print("pi_j(w) = exp(-lambda E_j(w))/Z_j, lambda=ln 2; q: bit flip / token resample / 5% jump.")
    print("Success s=pi_m(unique zero witness); exact target is lambda->inf conditional.")
    print()

    witness_fixtures = [fx for fx in FIXTURES if fx["name"] in ("F5_3", "F5_5", "F3_7")]
    witness_results = {}
    witness_state_cache = {}

    for fi, fx in enumerate(witness_fixtures):
        name = fx["name"]
        p, a, b, n = fx["p"], fx["a"], fx["b"], fx["n"]
        pts = orbits[name]
        enc = encs[name]
        m = ms[name]
        nx = ceil_log2(n)  # scalar bits
        states, index, tval, A, bit_of = witness_state_table(n, nx)
        N = len(states)
        q = make_witness_q(states, index, n, nx)
        witness_state_cache[name] = dict(states=states, index=index, tval=tval, A=A, bit_of=bit_of, q=q, b=nx)
        ks = target_scalars(n)[:1] if name == "F3_7" else target_scalars(n)
        R = 8 if N <= 200 else 5
        random_encs = []
        for r in range(R):
            rng = RNG(0x5EED2000 + fi * 1000 + r)
            perm = random_permutation(rng, n)
            random_encs.append([enc[perm[t]] for t in range(n)])
        plant = planted_encoding(n, m)
        instance_encs = [("elliptic", enc)] + [(f"rand{r:02d}", random_encs[r]) for r in range(R)] + [("planted", plant)]

        per_instance = []
        for iname, ienc in instance_encs:
            tms = []
            for ki, k in enumerate(ks):
                cQ = plant[k] if iname == "planted" else enc[k]
                do_cond = (N <= 12) and (ki == 0)
                wm = witness_metrics(q, states, index, tval, A, bit_of, ienc, cQ, n, nx, lam, do_cond, k)
                upd_worst(wm)
                tms.append(wm)
            min_gap = min(min(r["gap"] for r in tm["rows"]) for tm in tms)
            max_H = max(max(r["Hmean"] for r in tm["rows"]) for tm in tms)
            mean_H = float(np.mean([np.mean([r["Hmean"] for r in tm["rows"]]) for tm in tms]))
            phis = [r["phi"] for tm in tms for r in tm["rows"] if not math.isnan(r["phi"])]
            min_phi = min(phis) if phis else float("nan")
            mean_swap = float(np.mean([np.mean(tm["swaps"]) for tm in tms]))
            s_val = float(np.mean([tm["success"] for tm in tms]))
            per_instance.append(dict(name=iname, min_gap=min_gap, max_H=max_H,
                                     mean_H=mean_H, min_phi=min_phi,
                                     mean_swap=mean_swap, s=s_val, tms=tms))
        witness_results[name] = dict(per_instance=per_instance, ks=ks, m=m, n=n, N=N, b=nx, R=R)

        if name == "F5_5":
            print(f"--- detailed per-level table: witness {name} (n={n}, b={nx}, N={N}, m={m}, target k={ks[0]}) ---")
            ell = per_instance[0]
            rand_ps = per_instance[1:1 + R]
            plt = per_instance[-1]
            print("lvl   R0 | ell gap  ell H_j  ell phi succ | rand-med gap H_j | plant gap H_j succ | swap BC ov TV")
            for j in range(m + 1):
                er = ell["tms"][0]["rows"][j]
                pr = plt["tms"][0]["rows"][j]
                rr = [rp["tms"][0]["rows"][j] for rp in rand_ps]
                rg = float(np.median([x["gap"] for x in rr]))
                rh = float(np.median([x["Hmean"] for x in rr]))
                sw = ell["tms"][0]["swaps"][j] if j < m else float("nan")
                if j < m:
                    bc, ov, tv = ell["tms"][0]["overlaps"][j]
                else:
                    bc = ov = tv = float("nan")
                print(f"{j:>3} {int(er['R']):>5} | {er['gap']:>8.4f} {er['Hmean']:>8.3f} {fmt(er['phi']):>8} {er['success']:.4f} | "
                      f"{rg:>8.4f} {rh:>8.3f} | {pr['gap']:>8.4f} {pr['Hmean']:>8.3f} {pr['success']:.4f} | "
                      f"{fmt(sw)} {fmt(bc)} {fmt(ov)} {fmt(tv)}")
            print()

        ell = per_instance[0]
        plt = per_instance[-1]
        rand_ps = per_instance[1:1 + R]
        r_gaps = [rp["min_gap"] for rp in rand_ps]
        r_Hs = [rp["max_H"] for rp in rand_ps]
        r_phis = [rp["min_phi"] for rp in rand_ps if not math.isnan(rp["min_phi"])]
        better_gap = sum(1 for g in r_gaps if g > ell["min_gap"] + 1e-12)
        better_H = sum(1 for h in r_Hs if h < ell["max_H"] - 1e-12)
        # output-codebook mismatch histogram identity (over scalar values t=0..n-1)
        code_hist_ok = True
        wit_hist_ok = True
        for ti in range(len(ks)):
            for rp in rand_ps:
                if rp["tms"][ti]["energy_hist"] != ell["tms"][ti]["energy_hist"]:
                    wit_hist_ok = False
        cQ0 = enc[ks[0]]
        d_e = sorted(sum(1 for j in range(m) if enc[t][j] != cQ0[j]) for t in range(n))
        for iname, ienc in instance_encs:
            if iname.startswith("rand"):
                d_r = sorted(sum(1 for j in range(m) if ienc[t][j] != cQ0[j]) for t in range(n))
                if d_r != d_e:
                    code_hist_ok = False
        print(f"AGG wit {name:<5} n={n:>2} b={nx} N={N:>3} m={m} R={R:>2} | ell: gap={ell['min_gap']:.4f} meanH={ell['mean_H']:.3f} maxH={ell['max_H']:.3f} minphi={fmt(ell['min_phi'])} s={ell['s']:.4f} swap_mean={ell['mean_swap']:.4f} | "
              f"rand med: gap={np.median(r_gaps):.4f}[{min(r_gaps):.4f},{max(r_gaps):.4f}] maxH={np.median(r_Hs):.3f}[{min(r_Hs):.3f},{max(r_Hs):.3f}] minphi={fmt(np.median(r_phis)) if r_phis else 'nan'} | "
              f"plant gap={plt['min_gap']:.4f} maxH={plt['max_H']:.3f} s={plt['s']:.4f} | rand_better_gap={better_gap}/{R} rand_better_H={better_H}/{R} code_hist_eq={code_hist_ok} wit_hist_eq={wit_hist_ok}")
    print()

    # ======================================================================
    # SECTION 4: full joint replica-exchange chain on smallest toys
    # ======================================================================
    print("=" * 78)
    print("SECTION 4: full joint replica-exchange chains on smallest scalar toys")
    print("=" * 78)
    print("Joint step: prob 1/2 within-level update (level uniform, apply P_j);")
    print("            prob 1/2 adjacent exchange (pair uniform, MH swap).")
    print("Target Pi(state)=prod_j pi_j(s_j); verification on full joint matrices.")
    print("Hitting time to A={terminal replica energy E_m=0} averaged uniformly over all")
    print("joint starting states (target states h=0); Pi(A)=stationary success probability.")
    print("2-level ladder (levels 0,m) exact conductance by subset enumeration.")
    print()

    joint_results = {}
    joint_cases = [
        dict(name="F5_3", levels=[0, 1, 2, 3, 4], fi=0, R=5),
        dict(name="F5_5", levels=[0, 2, 4], fi=1, R=5),
    ]
    for case in joint_cases:
        name = case["name"]
        fx = next(f for f in FIXTURES if f["name"] == name)
        n = fx["n"]
        m = ms[name]
        enc = encs[name]
        ks = target_scalars(n)
        k0 = ks[0]
        q = make_scalar_q(n)
        R = case["R"]
        # instances
        random_encs = []
        for r in range(R):
            rng = RNG(0x5EED4000 + case["fi"] * 1000 + r)
            perm = random_permutation(rng, n)
            random_encs.append([enc[perm[s]] for s in range(n)])
        plant = planted_encoding(n, m)
        insts = [("elliptic", enc)] + [(f"rand{r:02d}", random_encs[r]) for r in range(R)] + [("planted", plant)]
        rows_out = []
        for iname, ienc in insts:
            cQ = plant[k0] if iname == "planted" else enc[k0]
            # all-level pi and P
            Kon = np.zeros((m + 1, n), dtype=float)
            pis = {}
            Ps = {}
            target = None
            for s in range(n):
                if ienc[s] == cQ:
                    target = s
            for j in range(m + 1):
                E = np.zeros(n, dtype=int)
                for s in range(n):
                    E[s] = sum(1 for i in range(min(j, m)) if ienc[s][i] != cQ[i])
                w = np.exp(-lam * E)
                pi = w / w.sum()
                pis[j] = pi
                Ps[j] = build_metropolis(q, pi)
            levels = case["levels"]
            states, index, Pj, Pi = build_joint_chain(n, levels, pis, Ps)
            db, stat = db_stationary_residuals(Pj, Pi)
            gap, lam2, asym = spectral_gap(Pj, Pi)
            upd_worst(dict(worst_db=db, worst_stat=stat, worst_asym=asym))
            # expected hitting time to terminal target event x_last == target,
            # averaged uniformly over all joint starting states (target states h=0)
            M = len(states)
            tgt_idx = [idx for idx, st in enumerate(states) if st[-1] == target]
            tgt_set = set(tgt_idx)
            comp = [idx for idx in range(M) if idx not in tgt_set]
            if comp:
                Mc = np.eye(len(comp)) - Pj[np.ix_(comp, comp)]
                rhs = np.ones(len(comp))
                sol = np.linalg.solve(Mc, rhs)
                resid = float(np.max(np.abs(Mc @ sol - rhs)))
                h = np.zeros(M)
                h[comp] = sol
                H_avg = float(h.mean())
                H_max = float(h.max())
            else:
                H_avg = H_max = resid = 0.0
            upd_worst(dict(worst_resid=resid))
            # stationary target probability
            PiA = float(Pi[tgt_idx].sum())
            rows_out.append(dict(name=iname, gap=gap, H_avg=H_avg, H_max=H_max,
                                 PiA=PiA, db=db, stat=stat, resid=resid, M=M))

        joint_results[(name, tuple(levels))] = rows_out
        ell = rows_out[0]
        plt = rows_out[-1]
        rand_rows = rows_out[1:1 + R]
        r_gaps = [r["gap"] for r in rand_rows]
        r_Hs = [r["H_avg"] for r in rand_rows]
        r_Pis = [r["PiA"] for r in rand_rows]
        print(f"JOINT {name} levels={case['levels']} state space={ell['M']} | ell gap={ell['gap']:.4f} H_avg={ell['H_avg']:.3f} Pi(A)={ell['PiA']:.4f} | "
              f"rand med[min,max]: gap={np.median(r_gaps):.4f}[{min(r_gaps):.4f},{max(r_gaps):.4f}] H_avg={np.median(r_Hs):.3f}[{min(r_Hs):.3f},{max(r_Hs):.3f}] Pi(A)={np.median(r_Pis):.4f} | "
              f"plant gap={plt['gap']:.4f} H_avg={plt['H_avg']:.3f} Pi(A)={plt['PiA']:.4f}")

    # smallest 2-level joint chain: exact conductance
    print()
    print("--- smallest joint ladder: n=3, levels [0,4], state space 9, exact conductance ---")
    fx = FIXTURES[0]
    name = "F5_3"
    n, m = fx["n"], ms[name]
    enc = encs[name]
    q = make_scalar_q(n)
    k0 = target_scalars(n)[0]
    R2 = 8
    random_encs = []
    for r in range(R2):
        rng = RNG(0x5EED5000 + r)
        perm = random_permutation(rng, n)
        random_encs.append([enc[perm[s]] for s in range(n)])
    plant = planted_encoding(n, m)
    insts = [("elliptic", enc)] + [(f"rand{r:02d}", random_encs[r]) for r in range(R2)] + [("planted", plant)]
    j2_rows = []
    for iname, ienc in insts:
        cQ = plant[k0] if iname == "planted" else enc[k0]
        target = [s for s in range(n) if ienc[s] == cQ][0]
        pis = {}
        Ps = {}
        for j in range(m + 1):
            E = np.zeros(n, dtype=int)
            for s in range(n):
                E[s] = sum(1 for i in range(min(j, m)) if ienc[s][i] != cQ[i])
            w = np.exp(-lam * E)
            pi = w / w.sum()
            pis[j] = pi
            Ps[j] = build_metropolis(q, pi)
        levels = [0, m]
        states, index, Pj, Pi = build_joint_chain(n, levels, pis, Ps)
        db, stat = db_stationary_residuals(Pj, Pi)
        gap, lam2, asym = spectral_gap(Pj, Pi)
        phi = conductance_exact(Pj, Pi)
        upd_worst(dict(worst_db=db, worst_stat=stat, worst_asym=asym))
        assert gap / 2.0 - 1e-9 <= phi <= math.sqrt(2.0 * gap) + 1e-9
        tgt_idx = [idx for idx, st in enumerate(states) if st[-1] == target]
        PiA = float(Pi[tgt_idx].sum())
        j2_rows.append(dict(name=iname, gap=gap, phi=phi, PiA=PiA))
    ell = j2_rows[0]
    plt = j2_rows[-1]
    rr = j2_rows[1:1 + R2]
    print(f"ell gap={ell['gap']:.4f} phi={ell['phi']:.4f} Pi(A)={ell['PiA']:.4f} | "
          f"rand med gap={np.median([r['gap'] for r in rr]):.4f} phi={np.median([r['phi'] for r in rr]):.4f} "
          f"range phi=[{min(r['phi'] for r in rr):.4f},{max(r['phi'] for r in rr):.4f}] | "
          f"plant gap={plt['gap']:.4f} phi={plt['phi']:.4f} Pi(A)={plt['PiA']:.4f}")
    print()

    # ======================================================================
    # SECTION 5: verification residuals and cost/stopping summary
    # ======================================================================
    print("=" * 78)
    print("SECTION 5: global verification residuals and cost/stopping summary")
    print("=" * 78)
    print(f"worst detailed-balance flux residual |pi_i P_ij - pi_j P_ji| : {global_worst['db']:.3e}")
    print(f"worst stationarity residual |pi P - pi|_inf                   : {global_worst['stat']:.3e}")
    print(f"worst reversible-similarity asymmetry                         : {global_worst['asym']:.3e}")
    print(f"worst hitting linear-system residual                          : {global_worst['resid']:.3e}")
    print(f"worst exchange-flux residual on adjacent pair kernels         : {global_worst['flux']:.3e}")
    print()

    print("Cost proxy from measured quantities (for orientation only; finite toys):")
    print("T = C_schedule + C_init + (L * tau * C_move)/s, with")
    print(" tau_proxy = max(mean H_j, 1/min(gap)) [sweeps], C_move=1 per replica sweep;")
    print(" C_schedule ~ L*m energy/coordinate-bit evaluations;")
    print(" hard C_init = sum_j n/|S_j| (public rejection from uniform Z_n; no oracle);")
    print(" soft C_init = L (one uniform draw per replica);")
    print(" memory ~ L*n scalar states (L*N witness states); verification C_verify ~ 1 scalar mult.")
    print("Hard-prefix top level S_m={k} is a geometry diagnostic, not an oracle-free initializer.")
    print("B = n^(1/3) is the Codex budget scale in the toy (stopping rule: cost > B).")
    print()
    print("fixture  n    B=n^(1/3) | family  L  ell_gap  ell_H    s      T_proxy   >B?  plant_T  >B?")
    for name in [f["name"] for f in FIXTURES]:
        fx = next(f for f in FIXTURES if f["name"] == name)
        n = fx["n"]
        B = n ** (1.0 / 3.0)
        # hard prefix
        hr = hard_results[name]
        ell = hr["per_instance"][0]
        plt = hr["per_instance"][-1]
        L = ms[name] + 1
        tau_e = max(ell["mean_H"], 1.0 / max(ell["min_gap"], 1e-300))
        C_sched = L * ms[name]
        T_e = C_sched + ell["init_rej"] + L * tau_e
        tau_p = max(plt["mean_H"], 1.0 / max(plt["min_gap"], 1e-300))
        T_p = C_sched + plt["init_rej"] + L * tau_p
        print(f"{name:<7} {n:>4} {B:>9.3f} | hard    {L:>2} {ell['min_gap']:>8.4f} {ell['mean_H']:>8.3f} 1.0000 {T_e:>9.2f} {str(T_e > B):<5} {T_p:>8.2f} {str(T_p > B):<5}")
        # soft
        sr = soft_results[name]
        ells = sr["per_instance"][0]
        plts = sr["per_instance"][-1]
        s_e = ells["s"]
        tau_e = max(ells["mean_H"], 1.0 / max(ells["min_gap"], 1e-300))
        C_init = L
        T_e = C_sched + C_init + L * tau_e / max(s_e, 1e-300)
        tau_p = max(plts["mean_H"], 1.0 / max(plts["min_gap"], 1e-300))
        T_p = C_sched + C_init + L * tau_p / max(plts["s"], 1e-300)
        print(f"{'':<7} {'':>4} {'':>9} | soft    {L:>2} {ells['min_gap']:>8.4f} {ells['mean_H']:>8.3f} {s_e:>6.4f} {T_e:>9.2f} {str(T_e > B):<5} {T_p:>8.2f} {str(T_p > B):<5}")
    print()
    for name in ["F5_3", "F5_5", "F3_7"]:
        fx = next(f for f in FIXTURES if f["name"] == name)
        n = fx["n"]
        B = n ** (1.0 / 3.0)
        wr = witness_results[name]
        ell = wr["per_instance"][0]
        plt = wr["per_instance"][-1]
        L = ms[name] + 1
        s_e = ell["s"]
        tau_e = max(ell["mean_H"], 1.0 / max(ell["min_gap"], 1e-300))
        C_sched = L * ms[name]
        C_init = L
        T_e = C_sched + C_init + L * tau_e / max(s_e, 1e-300)
        tau_p = max(plt["mean_H"], 1.0 / max(plt["min_gap"], 1e-300))
        T_p = C_sched + C_init + L * tau_p / max(plt["s"], 1e-300)
        print(f"witness {name:<5} n={n} N={wr['N']} B={B:.3f} | L={L} ell gap={ell['min_gap']:.4f} H={ell['mean_H']:.3f} s={s_e:.4f} T_proxy={T_e:.2f} >B={T_e > B} | plant T_proxy={T_p:.2f} >B={T_p > B}")
    print()
    print(f"Internal runtime: {time.perf_counter() - T0:.3f} s")


if __name__ == "__main__":
    main()
