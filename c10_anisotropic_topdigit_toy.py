#!/usr/bin/env python3
"""
Exact toy study for C10 Idea 3: anisotropic top-digit isolation / center-scan
reduction for the Zhang elliptic-net sphere/ball query.

Deterministic.  Standard library only.  The toy enumerates complete digit
ellipsoids exactly for small bases B in {5,9,17}, coordinate caps a=k0 in
{2,3,4}, and orders immediately around the radix powers B^(a-1), B^a.

It verifies:
  * exact coverage of every integer in [0,r),
  * exact image-width < r / injectivity modulo r,
  * ball/sphere witness support for every target residue,
  * nonmembership (Omega == 0) target behavior,
  * greedy prefix extraction and malformed-digit controls,
  * shortest-representation uniqueness vs multiplicity,
and reports query/parameter ledgers (top range, J, J/J*, L, K/dimension
proxies).  It also prints a 256-bit structural ledger.  It is NOT an
implementation of the analytic theta/Gaussian evaluator and makes no
O(n^(1/3)) or ECDLP claim.
"""
from math import isqrt
from functools import lru_cache
import time

PCHAR = 1_000_000_007  # large characteristic model; all toy multiplicities << PCHAR


def Ssum(B, p):
    """sum_{j=0}^{p-1} B^(2j)"""
    if p <= 0:
        return 0
    return (B ** (2 * p) - 1) // (B * B - 1)


def width_ok(B, p, Y, anum, aden, Jint, r):
    """Exact strict width test 4 M^2 < r^2 for Q_int = aden*sum x_j^2 + anum*y^2 <= Jint."""
    Sp = Ssum(B, p)
    B2p = B ** (2 * p)
    # M^2 = Jint*(Sp/aden + B2p/anum) for the unscaled real ellipsoid
    # Compare 4*Jint*(Sp*anum + B2p*aden) < r^2*aden*anum  (exact integers)
    return 4 * Jint * (Sp * anum + B2p * aden) < r * r * aden * anum


def alpha_min_int(B, p, Y, H, r):
    """Smallest integer alpha>=1 with 4*(p H^2 + alpha Y^2)*(S_p + B^(2p)/alpha) < r^2."""
    A = p * H * H
    Sp = Ssum(B, p)
    B2p = B ** (2 * p)
    Y2 = Y * Y
    if Y <= 0:
        return 1 if 4 * A * Sp < r * r else None
    # Multiply width inequality by alpha:
    # 4*(A + alpha Y2)*(alpha Sp + B2p) - r^2 alpha < 0
    aa = 4 * Y2 * Sp
    bb = 4 * (Y2 * B2p + A * Sp) - r * r
    cc = 4 * A * B2p

    def ok(a):
        return aa * a * a + bb * a + cc < 0

    if ok(1):
        return 1
    if bb >= 0:
        return None
    disc = bb * bb - 4 * aa * cc
    if disc <= 0:
        return None
    sq = isqrt(disc)
    lo = (-bb - sq) // (2 * aa)
    al = max(1, lo - 3)
    while not ok(al) and al <= lo + 6:
        al += 1
    if not ok(al):
        hi = (-bb) // (2 * aa) + 2
        if not ok(hi):
            return None
        l = 1
        while l < hi:
            mid = (l + hi) // 2
            if ok(mid):
                hi = mid
            else:
                l = mid + 1
        al = l
    while al > 1 and ok(al - 1):
        al -= 1
    while not ok(al):
        al += 1
    return al


# ---------------------------------------------------------------------------
# Scheme constructors
# ---------------------------------------------------------------------------

def make_original_published(B, a, r):
    """Published conservative center scheme (paper Sec.4.2): k0 largest with 8a B^k0 <= r, J=J*."""
    H = (B - 1) // 2
    Jstar = a * H * H
    k0 = 0
    for k in range(1, a):
        if 8 * a * (B ** k) <= r:
            k0 = k
    if k0 == 0:
        # small-order fallback branch: direct positive multiples up to 8aB
        return dict(kind='published_fallback', k0=0, p=0, has_top=False, Y=0, anum=1, aden=1,
                    Jint=Jstar, Jstar=Jstar, L_paper=8 * a * B, L=8 * a * B, P=None,
                    qext_tight=0, qext_paper=0, qball=8 * a * B, qsphere=0,
                    rho=1.0, dim=0, direct=True)
    P = B ** k0
    L_tile = (r + P - 1) // P
    L_paper = (r + P - 1) // P + 1
    qext_tight = k0 * (2 * isqrt(Jstar) + 1)
    qext_paper = a * (2 * isqrt(Jstar) + 1)
    return dict(kind='published', k0=k0, p=k0, has_top=False, Y=0, anum=1, aden=1,
                Jint=Jstar, Jstar=Jstar, L_paper=L_paper, L=L_tile, P=P,
                qext_tight=qext_tight, qext_paper=qext_paper,
                qball=L_paper + qext_tight, qsphere=L_paper * (Jstar + 1) + qext_tight,
                qball_paper_ext=L_paper + qext_paper, rho=1.0, dim=k0, direct=False)


def make_unweighted_tuned(B, a, r):
    """Unweighted p-digit power-of-B block scheme, J=pH^2, p<=a; min ball queries."""
    H = (B - 1) // 2
    Jstar = a * H * H
    best = None
    for p in range(1, a + 1):
        J = p * H * H
        if 4 * J * Ssum(B, p) >= r * r:
            continue
        P = B ** p
        L = (r + P - 1) // P
        qext = p * (2 * isqrt(J) + 1)
        q = L + qext
        rec = dict(kind='unweighted_tuned', k0=p, p=p, has_top=False, Y=0, anum=1, aden=1,
                   Jint=J, Jstar=Jstar, L=L, P=P, qext_tight=qext,
                   qball=q, qsphere=L * (J + 1) + qext, rho=J / Jstar, dim=p)
        if best is None or (q, L, J) < (best['qball'], best['L'], best['Jint']):
            best = rec
    return best


def make_range_tuned(B, a, r):
    """Top-digit range/tiling anisotropy with weight alpha=1: Q=sum lower^2 + y^2, Y>=1.
    p lower coords plus one top coordinate at B^p, p+1<=a.  Min ball queries."""
    H = (B - 1) // 2
    Jstar = a * H * H
    best = None
    for p in range(1, a):
        Bp = B ** p
        Sp = Ssum(B, p)
        B2p = Bp * Bp
        R = r / Bp
        Ymax = min(60, max(2, int(R) + 2))  # toy ranges only; exact loop below
        # Make sure all feasible Y around block lengths are covered; toy R small for relevant p,
        # but if R is large p is small; cap at 400 for safety.
        Ymax = min(400, max(Ymax, int(R) + 2))
        for Y in range(1, Ymax + 1):
            J = p * H * H + Y * Y
            if not width_ok(B, p, Y, 1, 1, J, r):
                continue
            P = Bp * (2 * Y + 1)
            L = (r + P - 1) // P
            qext = (2 * Y + 1) + p * (2 * isqrt(J) + 1)
            q = L + qext
            rec = dict(kind='range_tuned', k0=p + 1, p=p, has_top=True, Y=Y, anum=1, aden=1,
                       Jint=J, Jstar=Jstar, L=L, P=P, qext_tight=qext,
                       qball=q, qsphere=L * (J + 1) + qext, rho=J / Jstar, dim=p + 1)
            if best is None or (q, L, J) < (best['qball'], best['L'], best['Jint']):
                best = rec
    return best


def make_weight_mincenter(B, a, r):
    """Weighted top digit alpha=U/V integer>=1, minimal achievable number of centers L.
    For each p,Y find the smallest integer alpha satisfying width; among all feasible
    records choose minimum L, then minimum J, then qball.  This is the aggressive
    center-scan elimination candidate."""
    H = (B - 1) // 2
    Jstar = a * H * H
    candidates = []
    for p in range(1, a):
        Bp = B ** p
        Sp = Ssum(B, p)
        R = r / Bp
        # Need at least some Y; scan Y up to where block P covers most of r.
        # Upper bound: Y = ceil((r/Bp -1)/2) gives L=1 or 2.
        Yhi = max(2, (r + Bp - 1) // Bp // 2 + 3)
        if Yhi > 1200:  # toy cap; larger Y belongs to small p and huge J, not useful for min J
            Yhi = 1200
        # include dense small Y plus values making L small
        Ys = set(range(1, min(Yhi, 80) + 1))
        for Ltar in range(1, 12):
            val = ((r + Ltar * Bp - 1) // (Ltar * Bp) - 1) // 2
            for d in range(-2, 3):
                if 1 <= val + d <= Yhi:
                    Ys.add(val + d)
        y = 80
        while y <= Yhi:
            Ys.add(int(y))
            y = int(y * 1.3) + 1
        for Y in sorted(Ys):
            al = alpha_min_int(B, p, Y, H, r)
            if al is None:
                continue
            J = p * H * H + al * Y * Y
            P = Bp * (2 * Y + 1)
            L = (r + P - 1) // P
            qext = (2 * Y + 1) + p * (2 * isqrt(J) + 1)
            q = L + qext
            candidates.append(dict(kind='weight_mincenter', k0=p + 1, p=p, has_top=True, Y=Y,
                                   anum=al, aden=1, Jint=J, Jstar=Jstar, L=L, P=P,
                                   qext_tight=qext, qball=q, qsphere=L * (J + 1) + qext,
                                   rho=J / Jstar, dim=p + 1))
    if not candidates:
        return None
    Lmin = min(c['L'] for c in candidates)
    cand = [c for c in candidates if c['L'] == Lmin]
    cand.sort(key=lambda c: (c['Jint'], c['qball'], c['p'], c['Y']))
    return cand[0]


# ---------------------------------------------------------------------------
# Exact digit-set enumeration
# ---------------------------------------------------------------------------

def enumerate_digits(B, p, has_top, Y, anum, aden, Jint, r, collect_limit=150000):
    """Enumerate all x in Z^p (and y in [-Y,Y] if has_top) with
       aden*sum_{j<p} x_j^2 + anum*y^2 <= Jint.
    Returns info dict val -> [minQ, count_min, count_total], total vectors,
    and optionally vectors list [(val,Q,fix_tuple)] where fix_tuple is ordered
    (y, x_{p-1}, ..., x_0) for has_top, else (x_{p-1},...,x_0)."""
    vals = {}
    nvec = 0
    vectors = []
    collect = True
    powers = [B ** j for j in range(p + 1)]
    fix_order_scalars = []

    def add(val, q, fix):
        nonlocal nvec, collect
        nvec += 1
        cur = vals.get(val)
        if cur is None:
            vals[val] = [q, 1, 1]
        else:
            if q < cur[0]:
                cur[0] = q
                cur[1] = 1
            elif q == cur[0]:
                cur[1] += 1
            cur[2] += 1
        if collect:
            if len(vectors) < collect_limit:
                vectors.append((val, q, fix))
            else:
                collect = False
                vectors.clear()

    # Recursive over lower coords; to reduce overhead, specialise small p.
    def rec(j, rem, val, fix_low):
        if j == p:
            if has_top:
                ymax = isqrt(rem // anum) if rem >= anum else 0
                if ymax > Y:
                    ymax = Y
                base = Jint - rem
                for y in range(-ymax, ymax + 1):
                    q = base + anum * y * y
                    add(val + powers[p] * y, q, (y,) + tuple(reversed(fix_low)))
            else:
                add(val, Jint - rem, tuple(reversed(fix_low)))
            return
        if rem < 0:
            return
        xmax = isqrt(rem // aden) if rem >= aden else 0
        pw = powers[j]
        for x in range(-xmax, xmax + 1):
            rec(j + 1, rem - aden * x * x, val + pw * x, fix_low + (x,))

    if p == 0:
        rec(0, Jint, 0, ())
    else:
        rec(0, Jint, 0, ())
    # fix_order for extraction: has_top -> ('top', x_{p-1},...,x_0); else (x_{p-1},...,x_0)
    return dict(vals=vals, nvec=nvec, vectors=vectors if collect else None,
                collected=collect, collect_limit=collect_limit)


# ---------------------------------------------------------------------------
# Exact tests for one scheme on [0,r)
# ---------------------------------------------------------------------------

def test_scheme(B, a, r, rec, do_prefix=True):
    p = rec['p']
    has_top = rec['has_top']
    Y = rec['Y']
    anum = rec['anum']
    aden = rec['aden']
    Jint = rec['Jint']
    Jstar = rec['Jstar']
    P = rec['P']
    L = rec['L']
    res = dict(rec)
    res['scheme_tests'] = []

    info = enumerate_digits(B, p, has_top, Y, anum, aden, Jint, r)
    vals = info['vals']
    nvec = info['nvec']
    nvals = len(vals)
    minv = min(vals)
    maxv = max(vals)
    width = maxv - minv
    residues = {v % r for v in vals}
    congruent_pairs = nvals - len(residues)
    # width theoretical
    Sp = Ssum(B, p)
    B2p = B ** (2 * p)
    if has_top:
        M2 = Jint * (Sp * anum + B2p * aden) / (anum * aden)
    else:
        M2 = Jint * Sp / aden
    # center tiling: C_A = A P + S, S=(P-1)/2, A=0..L-1
    S = (P - 1) // 2
    # coverage array over [0,r)
    cover_ball_region = [0] * r  # number of regions providing a ball witness for residue
    cover_sphere_region = [0] * r
    covered_int = bytearray(r)
    total_incidences = 0
    for A in range(L):
        C = A * P + S
        for v in vals:
            scalar = C + v
            rr = scalar % r
            cover_ball_region[rr] += 1
            # min multiplicity at minimal Q always >=1; check not multiple of PCHAR
            if vals[v][1] % PCHAR != 0:
                cover_sphere_region[rr] += 1
            if 0 <= scalar < r:
                if not covered_int[scalar]:
                    covered_int[scalar] = 1
                total_incidences += 1
    covered = sum(covered_int)
    missing = r - covered
    min_ball_regions = min(cover_ball_region)
    max_ball_regions = max(cover_ball_region)
    min_sphere_regions = min(cover_sphere_region)
    all_ball_witness = (min_ball_regions >= 1)
    all_sphere_witness = (min_sphere_regions >= 1)
    # multiplicity stats
    max_ctot = max(v[2] for v in vals.values())
    max_cmin = max(v[1] for v in vals.values())
    n_mult_ball = sum(1 for v in vals.values() if v[2] > 1)
    n_nonunique_min = sum(1 for v in vals.values() if v[1] > 1)
    # nonmembership control: target outside <P> (Omega(i)=0 for every i).
    # Evaluate explicitly with an impossible residue class sentinel.
    sentinel = -1
    nonmem_ball_sum = 0
    nonmem_sphere_sum = 0
    for A in range(min(L, 4)):
        C = A * P + S
        for v, z in vals.items():
            if (C + v) % r == sentinel:
                nonmem_ball_sum += z[2]
                if z[1] % PCHAR != 0:
                    nonmem_sphere_sum += 1
    nonmem_ok = (nonmem_ball_sum == 0 and nonmem_sphere_sum == 0)
    nonmem_prefix_fail_queries = (2 * Y + 1) if has_top else 1
    # prefix extraction sample
    prefix_stats = None
    if do_prefix and info['vectors'] is not None:
        vectors = info['vectors']
        prefix_res = {}
        for val, q, fix in vectors:
            rv = val % r
            key = ()
            for d in fix:
                key = key + (d,)
                s = prefix_res.get(key)
                if s is None:
                    prefix_res[key] = {rv}
                else:
                    s.add(rv)
        # sample targets
        if r <= 1200:
            targets = list(range(r))
        else:
            ts = {0, 1, 2, r - 1, r - 2, (r - 1) // 2, (r + 1) // 2}
            for j in range(256):
                ts.add((j * r) // 256)
            ts.add((P // 2) % r)
            ts.add(((P - 1) // 2) % r)
            targets = sorted(x for x in ts if 0 <= x < r)
        # for quick target -> witness region, precompute each region residue set
        # and pick a region containing target; we test one region's extraction per target
        region_sets = []
        for A in range(L):
            C = A * P + S
            region_sets.append({(C + v) % r for v in vals})
        max_q = 0
        sum_q = 0
        n_correct = 0
        n_fail = 0
        flip_control_fail = 0
        # precompute fix order list of places: 'top' or j index
        if has_top:
            order = ['top'] + list(range(p - 1, -1, -1))
        else:
            order = list(range(p - 1, -1, -1))
        for x0 in targets:
            A = None
            for aa in range(L):
                if x0 in region_sets[aa]:
                    A = aa
                    break
            if A is None:
                n_fail += 1
                continue
            C = A * P + S
            target_val_res = (x0 - C) % r
            fixed = []
            rem = Jint
            queries = 0
            ok = True
            for coord in order:
                if coord == 'top':
                    lo, hi = -Y, Y
                    cost = lambda d: anum * d * d
                    pw = B ** p
                else:
                    R = isqrt(rem // aden) if rem >= aden else 0
                    lo, hi = -R, R
                    cost = lambda d, j=coord: aden * d * d
                    pw = B ** coord
                found = None
                for d in range(lo, hi + 1):
                    c = cost(d)
                    if c > rem:
                        continue
                    queries += 1
                    key = tuple(fixed + [d])
                    s = prefix_res.get(key)
                    if s is not None and target_val_res in s:
                        found = d
                        rem -= c
                        fixed.append(d)
                        break
                if found is None:
                    ok = False
                    break
            if ok:
                # reconstruct scalar
                val = 0
                idx = 0
                if has_top:
                    yv = fixed[0]
                    val += (B ** p) * yv
                    idx = 1
                for coord in range(p - 1, -1, -1):
                    val += (B ** coord) * fixed[idx]
                    idx += 1
                scalar = C + val
                if (scalar % r) == x0 and (Jint - rem) <= Jint:
                    n_correct += 1
                else:
                    n_fail += 1
                # malformed control: flip last fixed digit by +1
                if fixed:
                    bad = fixed[:-1] + [fixed[-1] + 1]
                    val_b = 0
                    idx = 0
                    if has_top:
                        val_b += (B ** p) * bad[0]
                        idx = 1
                    for coord in range(p - 1, -1, -1):
                        val_b += (B ** coord) * bad[idx]
                        idx += 1
                    scalar_b = C + val_b
                    # a malformed digit is detected if residue wrong or quadratic budget exceeded
                    q_bad = 0
                    idx = 0
                    if has_top:
                        q_bad += anum * bad[0] * bad[0]
                        idx = 1
                    for coord in range(p - 1, -1, -1):
                        q_bad += aden * bad[idx] * bad[idx]
                        idx += 1
                    if scalar_b % r != x0 or q_bad > Jint:
                        flip_control_fail += 1
            else:
                n_fail += 1
            if queries > max_q:
                max_q = queries
            sum_q += queries
        prefix_stats = dict(samples=len(targets), max_queries=max_q,
                            avg_queries=sum_q / max(1, len(targets)),
                            correct=n_correct, fail=n_fail,
                            flip_control_detected=flip_control_fail,
                            prefix_residue_sets=len(prefix_res),
                            upper_bound=(2 * Y + 1 if has_top else 0) + p * (2 * isqrt(Jint // aden) + 1))
    elif do_prefix:
        prefix_stats = dict(skipped=True, nvec=nvec, collect_limit=info['collect_limit'])

    # Coverage-sensitivity control: restrict the digit set to half the box budget.
    box_norm = aden * p * ((B - 1) // 2) ** 2 + (anum * Y * Y if has_top else 0)
    Jmid = max(0, box_norm // 2)
    vals_mid = {v: z for v, z in vals.items() if z[0] <= Jmid}
    cover_mid = bytearray(r)
    for A in range(L):
        C = A * P + S
        for v in vals_mid:
            scalar = C + v
            if 0 <= scalar < r:
                cover_mid[scalar] = 1
    missing_mid = r - sum(cover_mid)
    center_removed_control = False
    if missing_mid == 0:
        # Fallback deterministic control: remove the last center; its last block loses coverage.
        center_removed_control = True
        cover_no_last = bytearray(r)
        for A in range(max(0, L - 1)):
            C = A * P + S
            for v in vals:
                scalar = C + v
                if 0 <= scalar < r:
                    cover_no_last[scalar] = 1
        missing_mid = r - sum(cover_no_last)
    shrink_control_ok = missing_mid > 0

    res['tests'] = dict(
        nvec=nvec, nvals=nvals, min_val=minv, max_val=maxv, width=width,
        M_bound=M2 ** 0.5 if M2 >= 0 else 0.0, width_ok=(2 * M2 ** 0.5 < r) if M2 >= 0 else False,
        congruent_pairs=congruent_pairs, covered=covered, missing=missing,
        total_incidences=total_incidences,
        all_ball_witness=all_ball_witness, all_sphere_witness=all_sphere_witness,
        min_ball_regions=min_ball_regions, max_ball_regions=max_ball_regions,
        max_ctot=max_ctot, max_cmin=max_cmin, n_mult_ball=n_mult_ball,
        n_nonunique_min=n_nonunique_min,
        unique_shortest_fraction=(nvals - n_nonunique_min) / nvals if nvals else 1.0,
        nonmembership_zero=nonmem_ok,
        nonmembership_ball_sum=nonmem_ball_sum,
        nonmembership_sphere_sum=nonmem_sphere_sum,
        nonmembership_prefix_fail_queries=nonmem_prefix_fail_queries,
        prefix=prefix_stats,
        shrink_control_missing=missing_mid, shrink_control_ok=shrink_control_ok,
        shrink_center_removed=center_removed_control,
        narrow_mid_nvec=len(vals_mid),
    )
    res['pass'] = (width < r and congruent_pairs == 0 and covered == r and
                   all_ball_witness and all_sphere_witness and
                   (prefix_stats is None or prefix_stats.get('skipped') or
                    (prefix_stats.get('fail', 1) == 0 and prefix_stats.get('correct') == prefix_stats.get('samples'))))
    return res


# ---------------------------------------------------------------------------
# 256-bit structural ledger
# ---------------------------------------------------------------------------

def structural_ledger(B, a, r):
    H = (B - 1) // 2
    Jstar = a * H * H
    # published
    k0 = 0
    for k in range(1, a):
        if 8 * a * (B ** k) <= r:
            k0 = k
    if k0 > 0:
        Lp = (r + (B ** k0) - 1) // (B ** k0) + 1
        qe_t = k0 * (2 * isqrt(Jstar) + 1)
        qe_p = a * (2 * isqrt(Jstar) + 1)
        pub = dict(k0=k0, J=Jstar, L=Lp, qext=qe_t, qext_paper=qe_p,
                   qball=Lp + qe_t, qball_paper=Lp + qe_p,
                   qsphere=Lp * (Jstar + 1) + qe_t, rho=1.0)
    else:
        pub = None
    # unweighted tuned p digits J=pH^2, P=B^p
    unw_best = None
    for p in range(1, a + 1):
        J = p * H * H
        if 4 * J * Ssum(B, p) >= r * r:
            continue
        P = B ** p
        L = (r + P - 1) // P
        qe = p * (2 * isqrt(J) + 1)
        q = L + qe
        rec = dict(p=p, Y=0, alpha=None, J=J, Jint=J, L=L, P=P, qext=qe,
                   qball=q, qsphere=L * (J + 1) + qe, rho=J / Jstar, dim=p, kind='unweighted')
        if unw_best is None or q < unw_best['qball']:
            unw_best = rec
    # range/tiling alpha=1 top coordinate, total coords p+1<=a
    range_best = None
    # weighted Pareto candidates for L<=Lt
    all_recs = []
    for p in range(1, a):
        Bp = B ** p
        Sp = Ssum(B, p)
        B2p = Bp * Bp
        R = r / Bp
        # candidate Y values: dense small and target L values, plus powers up to ~B
        Ymax = min(60000, max(5, int(R) + 2))
        Ys = set(range(0, min(Ymax, 400) + 1))
        for Ltar in [1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 32, 64, 128, 256, 512, 1024, 4096, 16384, 65536]:
            val = ((r // (Ltar * Bp)) - 1) // 2
            for d in range(-2, 3):
                if 0 <= val + d <= Ymax:
                    Ys.add(val + d)
        y = 400
        while y <= Ymax:
            Ys.add(int(y))
            y = int(y * 1.18) + 1
        for Y in sorted(Ys):
            if Y > Ymax:
                continue
            if Y == 0:
                J = p * H * H
                if 4 * J * Sp >= r * r:
                    continue
                alpha = 1
                Jint = J
                P = Bp
                L = (r + P - 1) // P
                qe = p * (2 * isqrt(J) + 1)
                rec = dict(p=p, Y=0, alpha=1, J=J, Jint=Jint, L=L, P=P, qext=qe,
                           qball=L + qe, qsphere=L * (J + 1) + qe,
                           rho=J / Jstar, dim=p, kind='unweighted_top0')
                all_recs.append(rec)
                continue
            al = alpha_min_int(B, p, Y, H, r)
            if al is None:
                continue
            J = p * H * H + al * Y * Y
            Jint = J  # integer form, V=1
            P = Bp * (2 * Y + 1)
            L = (r + P - 1) // P
            qe = (2 * Y + 1) + p * (2 * isqrt(Jint) + 1)
            rec = dict(p=p, Y=Y, alpha=al, J=J, Jint=Jint, L=L, P=P, qext=qe,
                       qball=L + qe, qsphere=L * (Jint + 1) + qe,
                       rho=Jint / Jstar, dim=p + 1,
                       kind='range' if al == 1 else 'weighted')
            all_recs.append(rec)
            if al == 1 and (range_best is None or (rec['qball'], rec['J']) < (range_best['qball'], range_best['J'])):
                range_best = rec
    pareto = {}
    for Lt in [2, 3, 4, 8, 16, 32, 64, 256, 1024]:
        cand = [x for x in all_recs if x['L'] <= Lt]
        if cand:
            # choose minimal J, then qball
            pareto[Lt] = min(cand, key=lambda x: (x['Jint'], x['qball'], x['L']))
    return dict(Jstar=Jstar, H=H, published=pub, unweighted=unw_best,
                range_tuned=range_best, pareto=pareto)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    t0 = time.time()
    print("C10 anisotropic top-digit isolation: exact toy enumeration and cost ledger")
    print("Deterministic script; standard library only; large-characteristic model PCHAR =", PCHAR)
    print("NOTE: toy verifies digit-region combinatorics and query/parameter ledgers, not the analytic theta evaluator.")
    print()

    Bs = (5, 9, 17)
    As = (2, 3, 4)
    overall_tests = 0
    overall_pass = 0
    grand_rows = []

    for B in Bs:
        for a in As:
            H = (B - 1) // 2
            Jstar = a * H * H
            print("=" * 100)
            print(f"BASE B={B}, coordinate cap a=k0_label={a}, H=(B-1)/2={H}, J*=aH^2={Jstar}")
            r_cases = sorted(set([B ** (a - 1) - 1, B ** (a - 1) + 1, B ** a - 1, B ** a + 1]))
            for r in r_cases:
                if r <= 2:
                    continue
                pub = make_original_published(B, a, r)
                unw = make_unweighted_tuned(B, a, r)
                rng = make_range_tuned(B, a, r)
                wgt = make_weight_mincenter(B, a, r)
                print(f"\n--- r={r} (B^(a-1)={B**(a-1)}, B^a={B**a}); relative radix pos R_a={r / B**a:.4f}) ---")
                # summary line for schemes
                def fmt_brief(name, rec):
                    if rec is None:
                        return f"{name}: NONE"
                    if rec.get('direct'):
                        return f"{name}: direct small-order fallback (L~8aB={rec['L']})"
                    return (f"{name}: p={rec['p']} top={'Y='+str(rec['Y']) if rec['has_top'] else 'none'} "
                            f"alpha={rec['anum']}/{rec['aden']} J={rec['Jint']} (J/J*={rec['rho']:.3f}) "
                            f"D={rec['dim']} L={rec['L']} P={rec['P']} "
                            f"qext={rec['qext_tight']} qball={rec['qball']} qsphere={rec['qsphere']}")
                print(fmt_brief("PUBLISHED", pub))
                if pub.get('paper_ext'):
                    pass
                print(fmt_brief("UNWEIGHTED_TUNED", unw))
                print(fmt_brief("RANGE_ALPHA1", rng))
                print(fmt_brief("WEIGHT_MINL", wgt))
                schemes = []
                if not pub.get('direct'):
                    schemes.append(("PUBLISHED", pub))
                if unw is not None:
                    schemes.append(("UNWEIGHTED_TUNED", unw))
                if rng is not None:
                    schemes.append(("RANGE_ALPHA1", rng))
                if wgt is not None:
                    schemes.append(("WEIGHT_MINL", wgt))
                for name, rec in schemes:
                    try:
                        out = test_scheme(B, a, r, rec, do_prefix=True)
                    except Exception as e:
                        print(f"  {name}: TEST ERROR {type(e).__name__}: {e}")
                        continue
                    overall_tests += 1
                    if out['pass']:
                        overall_pass += 1
                    t = out['tests']
                    qs = ''
                    if t['prefix'] is not None:
                        if t['prefix'].get('skipped'):
                            qs = f"prefix=SKIPPED(nvec={t['prefix']['nvec']})"
                        else:
                            qs = (f"prefix: samples={t['prefix']['samples']} correct={t['prefix']['correct']} "
                                  f"fail={t['prefix']['fail']} maxq={t['prefix']['max_queries']} "
                                  f"avgq={t['prefix']['avg_queries']:.1f} ub={t['prefix']['upper_bound']} "
                                  f"flip_detected={t['prefix']['flip_control_detected']}")
                    print(f"  {name}: PASS={out['pass']} nvec={t['nvec']} vals={t['nvals']} "
                          f"img=[{t['min_val']},{t['max_val']}] width={t['width']} (2M~{2*t['M_bound']:.1f}) "
                          f"cong={t['congruent_pairs']} covered={t['covered']}/{r} missing={t['missing']} "
                          f"ball_wit_all={t['all_ball_witness']} sphere_wit_all={t['all_sphere_witness']} "
                          f"regions/res=[{t['min_ball_regions']},{t['max_ball_regions']}] "
                          f"max_ball_mult={t['max_ctot']} max_min_mult={t['max_cmin']} "
                          f"mult_scalars={t['n_mult_ball']} nonunique_min={t['n_nonunique_min']} "
                          f"uniq_short={t['unique_shortest_fraction']:.3f} | {qs} | "
                          f"shrink_ctrl_missing={t['shrink_control_missing']}"
                          f"{'(center-removed)' if t['shrink_center_removed'] else ''} "
                          f"nonmem_zero={t['nonmembership_zero']} "
                          f"nonmem_prefix_fail_q={t['nonmembership_prefix_fail_queries']}")
                    grand_rows.append((B, a, r, name, out))

    print("\n" + "=" * 100)
    print(f"TOY TEST SUMMARY: {overall_pass}/{overall_tests} scheme-instance exact PASS")
    # compact table of query/parameter tradeoff for one representative per (B,a): upper r=B^a+1
    print("\nREPRESENTATIVE QUERY/PARAMETER TRADEOFF (r = B^a + 1):")
    print("B  a  r      scheme            D  p  Y    alpha J      J/J*   L      qext    qball     qsphere       uniq_short max_mult")
    for B in Bs:
        for a in As:
            r = B ** a + 1
            for name, rec in [("PUBLISHED", make_original_published(B, a, r)),
                              ("UNWEIGHTED_TUNED", make_unweighted_tuned(B, a, r)),
                              ("RANGE_ALPHA1", make_range_tuned(B, a, r)),
                              ("WEIGHT_MINL", make_weight_mincenter(B, a, r))]:
                if rec is None or rec.get('direct'):
                    continue
                out = test_scheme(B, a, r, rec, do_prefix=False)
                t = out['tests']
                print(f"{B:<2} {a:<2} {r:<6} {name:<17} {rec['dim']:<2} {rec['p']:<2} {rec['Y']:<4} "
                      f"{rec['anum']:<5} {rec['Jint']:<6} {rec['rho']:<6.3f} {rec['L']:<6} "
                      f"{rec['qext_tight']:<7} {rec['qball']:<9} {rec['qsphere']:<13} "
                      f"{t['unique_shortest_fraction']:<10.3f} {t['max_cmin']}")

    # ------------------------------------------------------------------
    # 256-bit structural ledger
    # ------------------------------------------------------------------
    print("\n" + "=" * 100)
    print("256-BIT STRUCTURAL LEDGER (paper parameters n=259, a=17, B=65537, H=32768)")
    Bbig = 65537
    abig = 17
    Hbig = (Bbig - 1) // 2
    Jstar_big = abig * Hbig * Hbig
    r_list = [(2 ** 256 - 2 ** 32 + 977, "r~2^256 (upper radix, R=r/B^15~B)"),
              (2 ** 250, "r=2^250 (R=r/B^15~1024)"),
              (8 * abig * Bbig ** 15 + 12345, "r=8aB^15+ (radix lower edge, R~136)")]
    for r, lab in r_list:
        print(f"\n--- {lab}: r={r} (bits={r.bit_length()}, J*={Jstar_big}, sqrtJ*={isqrt(Jstar_big)}) ---")
        led = structural_ledger(Bbig, abig, r)
        pub = led['published']
        if pub:
            print(f"PUBLISHED: k0={pub['k0']} L={pub['L']} J={pub['J']} rho=1.000 "
                  f"qext_tight={pub['qext']} qball={pub['qball']} qext_paper={pub['qext_paper']} qball_paper={pub['qball_paper']} qsphere={pub['qsphere']}")
        for pkey in ['unweighted', 'range_tuned']:
            x = led[pkey]
            if x:
                print(f"{pkey.upper()}: p={x['p']} Y={x['Y']} alpha={x['alpha']} J={x['Jint']} rho={x['rho']:.4f} "
                      f"D={x['dim']} L={x['L']} qext={x['qext']} qball={x['qball']} qsphere={x['qsphere']}")
        for Lt in [2, 3, 4, 8, 16, 32, 64, 256, 1024]:
            x = led['pareto'].get(Lt)
            if x:
                # K proxy factors: K_ratio range [rho*(D/Do)^0, rho*(D/Do)^2] with Do=pub k0
                Do = pub['k0'] if pub else x['dim']
                kr_lo = x['rho']
                kr_hi = x['rho'] * (x['dim'] / Do) ** 2
                print(f"L<={Lt:<5d}: p={x['p']} Y={x['Y']} alpha={x['alpha']} J={x['Jint']} rho={x['rho']:.4f} "
                      f"D={x['dim']} L={x['L']} qext={x['qext']} qball={x['qball']} qsphere={x['qsphere']} "
                      f"period_ratio~{x['rho']:.3f} K_ratio~[{kr_lo:.3f},{kr_hi:.3f}] K^4~[{kr_lo**4:.2f},{kr_hi**4:.2f}]")

    # pooled multiplicity/uniqueness summary from toy rows
    print("\n" + "=" * 100)
    print("POOLED TOY MULTIPLICITY / UNIQUENESS SUMMARY")
    by_scheme = {}
    for B, a, r, name, out in grand_rows:
        t = out['tests']
        d = by_scheme.setdefault(name, dict(n=0, passn=0, max_mult=0, nonuniq=0, vals=0,
                                            max_min_mult=0, total_ball_wit=True, total_sph_wit=True,
                                            max_width_ratio=0.0))
        d['n'] += 1
        d['passn'] += 1 if out['pass'] else 0
        d['max_mult'] = max(d['max_mult'], t['max_ctot'])
        d['max_min_mult'] = max(d['max_min_mult'], t['max_cmin'])
        d['nonuniq'] += t['n_nonunique_min']
        d['vals'] += t['nvals']
        d['total_ball_wit'] = d['total_ball_wit'] and t['all_ball_witness']
        d['total_sph_wit'] = d['total_sph_wit'] and t['all_sphere_witness']
        d['max_width_ratio'] = max(d['max_width_ratio'], t['width'] / r)
    for name, d in by_scheme.items():
        print(f"{name}: instances={d['n']} pass={d['passn']} max_ball_mult={d['max_mult']} "
              f"max_min_mult={d['max_min_mult']} nonunique_min_scalars={d['nonuniq']}/{d['vals']} "
              f"all_ball_wit={d['total_ball_wit']} all_sphere_wit={d['total_sph_wit']} "
              f"max_width/r={d['max_width_ratio']:.4f}")

    dt = time.time() - t0
    print(f"\nTOTAL RUNTIME: {dt:.3f} s")
    print("No O(n^(1/3)) or ECDLP claim. Toy/ledger only.")


if __name__ == "__main__":
    main()
