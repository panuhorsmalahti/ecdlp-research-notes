#!/usr/bin/env python3
"""
c10_column_planning_toy.py

Exact small-scale study of Idea 18 (joint planning of elliptic-net columns /
ordinates) against Zhang's official TeX, Sections 3-4 (nets.tex, search.tex)
and Sections 5-10 (tate/lifting/arithmetic/cost.tex).

Deterministic, standard-library only.  No O(n^(1/3)) / ECDLP claim.
"""

import math
import random
import time
from itertools import combinations

START = time.perf_counter()

# ============================================================================
# Basic arithmetic / elliptic curve (short Weierstrass y^2 = x^3 + A x + B)
# ============================================================================

def invp(a, p):
    a %= p
    if a == 0:
        raise ZeroDivisionError
    return pow(a, p - 2, p)

def on_curve(P, p, A, B):
    if P is None:
        return True
    x, y = P
    return (y * y - (x * x * x + A * x + B)) % p == 0

def padd(P, Q, p, A):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        lam = (3 * x1 * x1 + A) % p * invp(2 * y1 % p, p) % p
    else:
        lam = (y2 - y1) % p * invp((x2 - x1) % p, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)

def pneg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)

def pmul(n, P, p, A):
    if n < 0:
        return pmul(-n, pneg(P, p), p, A)
    R = None
    Q = P
    while n:
        if n & 1:
            R = padd(R, Q, p, A)
        Q = padd(Q, Q, p, A)
        n >>= 1
    return R

def point_order(P, p, A, bound=5000):
    R = None
    for n in range(1, bound + 1):
        R = padd(R, P, p, A)
        if R is None:
            return n
    return None

# ============================================================================
# Affine forms in k0 scalar digits x_0,...,x_{k0-1}
# Affine = (const, c_0, ..., c_{k0-1})
# ============================================================================

def aff_zero(k0):
    return (0,) * (k0 + 1)

def aff_const(c, k0):
    return (c,) + (0,) * k0

def aff_var(k0, j, coeff=1):
    a = [0] * (k0 + 1)
    a[1 + j] = coeff
    return tuple(a)

def aff_add(a, b):
    return tuple(x + y for x, y in zip(a, b))

def aff_sub(a, b):
    return tuple(x - y for x, y in zip(a, b))

def aff_scale(a, c):
    return tuple(x * c for x in a)

def aff_is_zero(a):
    return all(x == 0 for x in a)

def aff_height_paper(a, ceil_sqrtJ):
    # ||v0||_1 + ceil(sqrt J) sum_j ||v_j'||_1 summed over coords,
    # applied to a single coordinate's affine form: |a0| + ceil_sqrtJ * sum |a_j|.
    return abs(a[0]) + ceil_sqrtJ * sum(abs(x) for x in a[1:])

# Polynomials of degree <= 2 in k0 variables, dict exponent tuple -> int
def poly_from_aff(a):
    k0 = len(a) - 1
    d = {}
    if a[0]:
        d[(0,) * k0] = a[0]
    for j, c in enumerate(a[1:]):
        if c:
            e = [0] * k0
            e[j] = 1
            d[tuple(e)] = c
    return d

def poly_add(a, b):
    r = dict(a)
    for e, c in b.items():
        v = r.get(e, 0) + c
        if v:
            r[e] = v
        elif e in r:
            del r[e]
    return r

def poly_scale(a, c):
    if c == 0:
        return {}
    return {e: v * c for e, v in a.items() if v * c}

def poly_mul_aff(a, b):
    # a,b affine forms; product has degree <=2
    r = {}
    la = poly_from_aff(a)
    lb = poly_from_aff(b)
    for ea, ca in la.items():
        for eb, cb in lb.items():
            e = tuple(x + y for x, y in zip(ea, eb))
            v = r.get(e, 0) + ca * cb
            if v:
                r[e] = v
            elif e in r:
                del r[e]
    return r

def poly_l1(p):
    return sum(abs(v) for v in p.values())

# ============================================================================
# Base expansions, chain, quotients (official search.tex Sec. 4.3 / nets.tex)
# ============================================================================

def base_digits(n, base):
    if n < 0:
        raise ValueError
    if n == 0:
        return []
    out = []
    while n:
        out.append(n % base)
        n //= base
    return out

def build_chain(M, Y):
    """Unsigned chain from search.tex: base-Y digits; even c split (c-1)+1."""
    digs = base_digits(M, Y)
    steps = []
    for h, c in enumerate(digs):
        if c == 0:
            continue
        if c % 2 == 1:
            steps.append(c * (Y ** h))
        else:
            steps.append((c - 1) * (Y ** h))
            steps.append(1 * (Y ** h))
    # endpoints increasing because place h increases and split pieces positive
    A = [0]
    for b in steps:
        A.append(A[-1] + b)
    assert A[-1] == M
    assert all(b > 0 and b % 2 == 1 for b in steps)
    return steps, A

def step_val_h(b, Y):
    h = 0
    c = b
    while c % Y == 0:
        c //= Y
        h += 1
    return c, h

def quotient_list_for_step(b, Y):
    """Expand C_{b,v} for odd b=c Y^h via search.tex (4.4? eq:chain)."""
    c, h = step_val_h(b, Y)
    assert c < Y
    out = []
    if c > 1:
        out.append((c, h))          # C_{c,Y^h v}
    # product_{s<h} C_{Y,Y^s v}
    for s in range(h):
        out.append((Y, s))
    return out

# ============================================================================
# Factors for the whole query Omega: W and C factors with old index affine vec
# ============================================================================

def build_factors(rank, M, Y, B, g, d, k0, C, A, steps, qlists, quot_betas):
    """
    Return (raw_factors, term_meta).
    Factor old index vector has components:
      rank 1: [ A_mult * i(x) + eps ]
      rank 2: [ A_mult * i(x) + eps,  -A_mult ]
    For W endpoint: A_mult=A_h, eps=1, mult=2 (squared).
    For W middle:   A_mult=A_j+A_{j+1}, eps=2, mult=1.
    For Q factor:   A_mult=Y^s, eps=0, beta=beta, shift=s.
    constant_flag: 'one' for W_{A_0v+e}=W_e=1 or W_{A_t v+e}=W_e=1
                   (A_t=M annihilates P,Q);
                   'Z1' for middle A_j+A_{j+1}=M -> W_{Mv+2e}=W_{2e}=Z_1.
    """
    i_aff = [C] + [B ** j for j in range(k0)]
    t = len(steps)
    raw = []
    term_meta = []
    fid = 0
    for j in range(t):
        term_meta.append({'term': j, 'step': steps[j],
                          'b_digits': step_val_h(steps[j], Y),
                          'ordinary_ids': [], 'quotient_ids': []})
        # squared endpoint factors h != j,j+1, h=0..t
        for h in range(t + 1):
            if h == j or h == j + 1:
                continue
            Am = A[h]
            eps = 1
            comp1 = aff_add(aff_scale(tuple(i_aff), Am), aff_const(eps, k0))
            old_vec = [comp1]
            if rank == 2:
                old_vec.append(aff_const(-Am, k0))
            cflag = None
            if h == 0 or h == t:
                cflag = 'one'   # W_e=1
            f = {'id': fid, 'kind': 'W', 'term': j, 'label': f'sq A={Am}', 'h': h,
                 'mult': 2, 'A': Am, 'eps': eps, 'beta': None, 'shift': None,
                 'old_vec': old_vec, 'const_flag': cflag}
            raw.append(f)
            term_meta[-1]['ordinary_ids'].append(fid)
            fid += 1
        # middle factor
        Amp = A[j] + A[j + 1]
        comp1 = aff_add(aff_scale(tuple(i_aff), Amp), aff_const(2, k0))
        old_vec = [comp1]
        if rank == 2:
            old_vec.append(aff_const(-Amp, k0))
        cflag = 'Z1' if Amp == M else None
        f = {'id': fid, 'kind': 'W', 'term': j, 'label': f'mid A={Amp}', 'h': None,
             'mult': 1, 'A': Amp, 'eps': 2, 'beta': None, 'shift': None,
             'old_vec': old_vec, 'const_flag': cflag}
        raw.append(f)
        term_meta[-1]['ordinary_ids'].append(fid)
        fid += 1
        # quotient factors for this step
        for (beta, s) in qlists[j]:
            Am = Y ** s
            comp1 = aff_scale(tuple(i_aff), Am)  # eps=0
            old_vec = [comp1]
            if rank == 2:
                old_vec.append(aff_const(-Am, k0))
            f = {'id': fid, 'kind': 'Q', 'term': j, 'label': f'C_{{{beta},Y^{s}v}}',
                 'h': None, 'mult': 1, 'A': Am, 'eps': 0, 'beta': beta, 'shift': s,
                 'old_vec': old_vec, 'const_flag': None}
            raw.append(f)
            term_meta[-1]['quotient_ids'].append(fid)
            fid += 1
    return raw, term_meta

# ============================================================================
# Canonical Section 4 column support and convolution coefficients
# ============================================================================

def build_canonical(rank, factors, B, g, Y, k0, C, d):
    """
    Columns from actual expressions:
      e1 columns B^l e_1 (l = g*r + p, r base-Y digit place of multiplier A,
      p base-B input digit place of center C or variable x_p).
      e2 columns Y^s e_2 (s base-Y digit place of multiplier A;
      for quotient w=Y^s v this is precisely shift s).
    Returns canonical columns info, and coefficients for every factor.
    """
    c_digits = base_digits(C, B)
    maxp = max(k0, len(c_digits))
    Pin = []
    for p in range(maxp):
        cp = c_digits[p] if p < len(c_digits) else 0
        vidx = p if p < k0 else None
        if cp != 0 or vidx is not None:
            Pin.append((p, cp, vidx))
    # Determine Lset, Sset from raw factors
    Lset = {0}
    Sset = set()
    for f in factors:
        # relevant multipliers: e1 coordinate multiplier A (same for e2 -A)
        A = f['A']
        digs = base_digits(A, Y)
        for r, ar in enumerate(digs):
            if ar == 0:
                continue
            for (p, cp, vidx) in Pin:
                if cp != 0 or vidx is not None:
                    Lset.add(g * r + p)
            if rank == 2:
                Sset.add(r)
    Ls = sorted(Lset)
    Ss = sorted(Sset)
    cols = []
    for l in Ls:
        vec = [B ** l] + ([0] if rank == 2 else [])
        cols.append({'kind': 'e1', 'exp': l, 'vec': tuple(vec)})
    for s in Ss:
        vec = [0, Y ** s]
        cols.append({'kind': 'e2', 'exp': s, 'vec': tuple(vec)})
    idx_e1 = {l: i for i, l in enumerate(Ls)}
    idx_e2 = {s: len(Ls) + i for i, s in enumerate(Ss)}
    # Coefficients for each factor
    coeffs_by_factor = []
    for f in factors:
        A = f['A']
        eps = f['eps']
        digs = base_digits(A, Y)
        vec = [aff_zero(k0) for _ in cols]
        # e1 convolution
        for r, ar in enumerate(digs):
            if ar == 0:
                continue
            for (p, cp, vidx) in Pin:
                l = g * r + p
                ci = idx_e1[l]
                if cp:
                    vec[ci] = aff_add(vec[ci], aff_const(ar * cp, k0))
                if vidx is not None:
                    vec[ci] = aff_add(vec[ci], aff_var(k0, vidx, ar))
        if eps:
            vec[idx_e1[0]] = aff_add(vec[idx_e1[0]], aff_const(eps, k0))
        # e2: -A = sum -digit_s(A) Y^s
        if rank == 2:
            for s, ds in enumerate(digs):
                if ds:
                    vec[idx_e2[s]] = aff_add(vec[idx_e2[s]], aff_const(-ds, k0))
        coeffs_by_factor.append(vec)
        # verify old_vec reconstruction exactly
        recon = [aff_zero(k0) for _ in range(rank)]
        for ci, u in enumerate(vec):
            if aff_is_zero(u):
                continue
            colv = cols[ci]['vec']
            for rdim in range(rank):
                if colv[rdim]:
                    recon[rdim] = aff_add(recon[rdim], aff_scale(u, colv[rdim]))
        assert all(recon[r] == f['old_vec'][r] for r in range(rank)), \
            ("canonical reconstruction failed", f)
    return {'cols': cols, 'Ls': Ls, 'Ss': Ss, 'idx_e1': idx_e1, 'idx_e2': idx_e2,
            'Pin': Pin, 'coeffs': coeffs_by_factor}

# ============================================================================
# Plans: keep subset of canonical columns, greedy admissibility shifts
# ============================================================================

class CurveEnv:
    def __init__(self, p, Acur, Bcur, P, Q=None):
        self.p = p
        self.Acur = Acur
        self.Bcur = Bcur
        self.P = P
        self.Q = Q
        self.r = point_order(P, p, Acur)
        assert self.r is not None
        if Q is not None:
            assert on_curve(Q, p, Acur, Bcur)
        self._pt_cache = {}

    def vec_point(self, vec):
        # vec length 1 or 2, evaluate [vec0]P (+ [vec1]Q)
        key = tuple(vec)
        if key in self._pt_cache:
            return self._pt_cache[key]
        R = pmul(vec[0], self.P, self.p, self.Acur)
        if len(vec) == 2 and vec[1]:
            R = padd(R, pmul(vec[1], self.Q, self.p, self.Acur), self.p, self.Acur)
        self._pt_cache[key] = R
        return R

def col_point(env, col, c_shift=0):
    vec = list(col['vec'])
    vec[0] += c_shift
    return env.vec_point(vec)

def column_classes(env, cols, shifts=None):
    """Return class stats for columns (optionally shifted)."""
    pts = []
    for i, col in enumerate(cols):
        c = 0 if shifts is None else shifts[i]
        pts.append(col_point(env, col, c))
    zero = sum(1 for P in pts if P is None)
    xmap = {}
    for idx, P in enumerate(pts):
        if P is None:
            continue
        xmap.setdefault(P[0], []).append(idx)
    eq_classes = [v for v in xmap.values() if len(v) > 1]
    neg_pairs = 0
    for v in xmap.values():
        for a in range(len(v)):
            for b in range(a + 1, len(v)):
                Pa, Pb = pts[v[a]], pts[v[b]]
                if (Pa[1] + Pb[1]) % env.p == 0:
                    neg_pairs += 1
    # also exact equal point pairs
    eq_pairs = 0
    for a in range(len(pts)):
        if pts[a] is None:
            continue
        for b in range(a + 1, len(pts)):
            if pts[a] == pts[b]:
                eq_pairs += 1
    return {'pts': pts, 'zero': zero, 'x_classes': len(xmap),
            'x_collision_classes': eq_classes, 'negation_pairs': neg_pairs,
            'equal_point_pairs': eq_pairs}

def plan_keep_indices(canon, rank):
    cols = canon['cols']
    # mandatory: e1 exp0 and (rank2) smallest e2 exp (should 0)
    mand = [canon['idx_e1'][0]]
    if rank == 2:
        Ss = canon['Ss']
        if Ss:
            mand.append(canon['idx_e2'][Ss[0]])
    return sorted(set(mand))

def build_plan(env, canon, old_factors, rank, keep_ids, B, Y):
    """
    Reexpress all old factor indices using kept unshifted columns, choose
    greedy admissible shifts c_j in 0..2j-1, return plan dict or None.
    """
    cols = canon['cols']
    keep_set = set(keep_ids)
    e1_kept = sorted([ci for ci in keep_ids if cols[ci]['kind'] == 'e1'],
                     key=lambda ci: cols[ci]['exp'])
    e2_kept = sorted([ci for ci in keep_ids if cols[ci]['kind'] == 'e2'],
                     key=lambda ci: cols[ci]['exp'])
    # canonical order: first e1 exp0, rest e1 ascending, e2 ascending
    first_e1 = canon['idx_e1'][0]
    if first_e1 not in keep_set:
        return None
    ordered = [first_e1] + [ci for ci in e1_kept if ci != first_e1] + e2_kept
    s = len(ordered)
    pos_of = {ci: k for k, ci in enumerate(ordered)}
    # Representation matrix: canonical column ci -> kept column coefficients
    rep = {}
    for ci, col in enumerate(cols):
        if ci in keep_set:
            rep[ci] = {ci: 1}
        elif col['kind'] == 'e1':
            l = col['exp']
            cand = [cj for cj in e1_kept if cols[cj]['exp'] <= l]
            if not cand:
                return None
            cj = max(cand, key=lambda x: cols[x]['exp'])
            rep[ci] = {cj: B ** (l - cols[cj]['exp'])}
        else:
            s_exp = col['exp']
            cand = [cj for cj in e2_kept if cols[cj]['exp'] <= s_exp]
            if not cand:
                return None
            cj = max(cand, key=lambda x: cols[x]['exp'])
            rep[ci] = {cj: Y ** (s_exp - cols[cj]['exp'])}
    # Pre-shift coefficients w_keep for each factor
    k0 = len(old_factors[0]['old_vec'][0]) - 1
    w_keep_all = []
    for f in old_factors:
        u_can = canon['coeffs'][f['id']]
        wk = [aff_zero(k0) for _ in range(s)]
        for ci, u in enumerate(u_can):
            if aff_is_zero(u):
                continue
            for cj, mult in rep[ci].items():
                wk[pos_of[cj]] = aff_add(wk[pos_of[cj]], aff_scale(u, mult))
        w_keep_all.append(wk)
    # Greedy shifts & admissibility
    shifts = [0] * s
    used_x = set()
    pt0 = col_point(env, cols[ordered[0]], 0)
    if pt0 is None:
        return None
    used_x.add(pt0[0])
    pts = [pt0]
    cand_tests = 0
    point_adds = 0
    prev_checks = 0
    shifts_ok = True
    for pos in range(1, s):
        j1 = pos + 1  # 1-based column index
        col = cols[ordered[pos]]
        baseP = col_point(env, col, 0)
        candP = baseP
        chosen = None
        for c in range(0, 2 * j1):
            # candidate is baseP + c P computed incrementally
            if c > 0:
                candP = padd(candP, env.P, env.p, env.Acur)
                point_adds += 1
            cand_tests += 1
            prev_checks += pos
            if candP is not None and candP[0] not in used_x:
                chosen = (c, candP)
                break
        if chosen is None:
            shifts_ok = False
            break
        shifts[pos] = chosen[0]
        pts.append(chosen[1])
        used_x.add(chosen[1][0])
    if not shifts_ok:
        plan = {'ok': False, 'keep': ordered, 's': s, 'reason': 'no admissible shift in 0..2j-1',
                'cand_tests': cand_tests, 'point_adds': point_adds}
        return plan
    # Post-shift coefficients (first column absorbs -sum c_j w_j)
    final_coeffs = []
    for wk in w_keep_all:
        wf = [wk[0]] + wk[1:]
        for pos in range(1, s):
            if shifts[pos]:
                wf[0] = aff_sub(wf[0], aff_scale(wk[pos], shifts[pos]))
        final_coeffs.append(wf)
    # shifted column vectors, verify reconstruction
    shifted_cols = []
    for pos, ci in enumerate(ordered):
        vec = list(cols[ci]['vec'])
        vec[0] += shifts[pos]
        shifted_cols.append({'kind': cols[ci]['kind'], 'exp': cols[ci]['exp'],
                             'vec': tuple(vec), 'canon_id': ci, 'shift': shifts[pos]})
    recon_fail = 0
    for f in old_factors:
        wf = final_coeffs[f['id']]
        recon = [aff_zero(k0) for _ in range(rank)]
        for pos, u in enumerate(wf):
            if aff_is_zero(u):
                continue
            colv = shifted_cols[pos]['vec']
            for rdim in range(rank):
                if colv[rdim]:
                    recon[rdim] = aff_add(recon[rdim], aff_scale(u, colv[rdim]))
        if not all(recon[r] == f['old_vec'][r] for r in range(rank)):
            recon_fail += 1
    plan = {
        'ok': True, 'keep': ordered, 's': s, 'shifts': shifts,
        'shifted_cols': shifted_cols, 'coeffs': final_coeffs,
        'pts': pts, 'cand_tests': cand_tests, 'point_adds': point_adds,
        'prev_checks': prev_checks, 'recon_fail': recon_fail,
        'exclusion_budget': s * s - 1,
        'points_flat': [],
    }
    return plan

# ============================================================================
# Plan metrics: heights, e0, K, N, W, proxy cost, normalization exponents
# ============================================================================

def compute_metrics(plan, raw_factors, term_meta, factor_filter, rank, Y, k0, ceil_sqrtJ, compute_J=True):
    """
    factor_filter: None (=all raw) or callable(f)->bool selecting effective factors.
    """
    if not plan.get('ok'):
        return None
    s = plan['s']
    coeffs = plan['coeffs']
    sel = [f for f in raw_factors if (factor_filter is None or factor_filter(f))]
    H_W = 0
    H_C = 0
    factor_H = {}
    for f in sel:
        wf = coeffs[f['id']]
        h = sum(aff_height_paper(a, ceil_sqrtJ) for a in wf)
        factor_H[f['id']] = h
        if f['kind'] == 'W':
            if h > H_W:
                H_W = h
        else:
            if h > H_C:
                H_C = h
    # per term h0,h1,sum b^2 and e0
    t = len(term_meta)
    h0_terms = []
    h1_terms = []
    b2_terms = []
    for j in range(t):
        h0 = 0
        for fid in term_meta[j]['ordinary_ids']:
            f = raw_factors[fid]
            if f['kind'] != 'W':
                continue
            if factor_filter is not None and not factor_filter(f):
                continue
            h0 += f['mult']
        b2 = 0
        h1 = 0
        for fid in term_meta[j]['quotient_ids']:
            f = raw_factors[fid]
            if factor_filter is not None and not factor_filter(f):
                continue
            b2 += f['beta'] ** 2
            h1 += f['mult']
        h0_terms.append(h0)
        h1_terms.append(h1)
        b2_terms.append(b2)
    e0_terms = [h0_terms[j] * H_W * H_W + (H_C + 2) ** 2 * b2_terms[j] for j in range(t)]
    e0 = max(e0_terms) if e0_terms else 0
    h0_max = max(h0_terms) if h0_terms else 0
    h1_max = max(h1_terms) if h1_terms else 0
    b2_max = max(b2_terms) if b2_terms else 0
    K = max(4 * Y * Y, 128 * s * s * (e0 + 1))
    # nominal proxies (explicitly declared in note):
    N_nom = 1 + 3 * K
    # column-dependent positivity-pair proxy: s(s+1) unit-power slots (Tate + J_T), W=3 J0 r with J0=1
    W_nom = 3 * s * (s + 1)
    outer = K ** 4 + N_nom * K + N_nom ** 3 + K + N_nom
    cost_proxy = (2 ** s) * outer * W_nom
    log2_cost = math.log2(cost_proxy)
    # Normalization exponent norms H_J (max over selected factors)
    H_J = 0
    if compute_J:
        for f in sel:
            wf = coeffs[f['id']]
            # sumu is affine (sum of coordinate affine forms)
            sum_aff = aff_zero(k0)
            for a in wf:
                sum_aff = aff_add(sum_aff, a)
            total = 0
            for uk in wf:
                # A_k(u) = 2 u_k^2 - u_k * sum_m u_m
                uk2 = poly_mul_aff(uk, uk)
                term1 = poly_scale(uk2, 2)
                prod = poly_mul_aff(uk, sum_aff)
                Ak = poly_add(term1, poly_scale(prod, -1))
                total += poly_l1(Ak)
            for a in range(s):
                for b in range(a + 1, s):
                    total += poly_l1(poly_mul_aff(wf[a], wf[b]))
            if total > H_J:
                H_J = total
    return {
        's': s, 'branches': 2 ** s, 'H_W': H_W, 'H_C': H_C,
        'h0_max': h0_max, 'h1_max': h1_max, 'b2_max': b2_max,
        'e0': e0, 'K': K, 'N_nom': N_nom, 'W_nom': W_nom,
        'outer': outer, 'cost_proxy': cost_proxy, 'log2_cost': log2_cost,
        'H_J': H_J, 'norm_terms': s * (s + 1) // 2,
        'h0_terms': h0_terms, 'h1_terms': h1_terms, 'b2_terms': b2_terms,
        'e0_terms': e0_terms, 'factor_H': factor_H,
    }

# ============================================================================
# Exact finite-field net checks for change-of-basis normalization J_T
# ============================================================================

def basis_functions(u):
    # 1, x, y, x^2, xy, x^3, ... ordered by pole order
    out = [(0, 0)]
    for j in range(1, u):
        pole = j + 1
        if pole % 2 == 0:
            out.append((pole // 2, 0))
        else:
            out.append(((pole - 3) // 2, 1))
    return out

def det_mod(mat, p):
    n = len(mat)
    if n == 0:
        return 1
    M = [row[:] for row in mat]
    det = 1
    for i in range(n):
        piv = None
        for r in range(i, n):
            if M[r][i] % p:
                piv = r
                break
        if piv is None:
            return 0
        if piv != i:
            M[i], M[piv] = M[piv], M[i]
            det = (-det) % p
        pv = M[i][i] % p
        det = det * pv % p
        iv = invp(pv, p)
        for r in range(i + 1, n):
            if M[r][i] % p:
                fac = M[r][i] * iv % p
                for c in range(i, n):
                    M[r][c] = (M[r][c] - fac * M[i][c]) % p
    return det % p

def series_f_fp(a, yflag, xi, b, h, p):
    s = 0
    for r in range(0, min(a, h) + 1):
        if not yflag:
            if r == h:
                s += math.comb(a, r) * pow(xi, a - r, p)
        else:
            k = h - r
            br = b[k] if 0 <= k < len(b) else 0
            s += math.comb(a, r) * pow(xi, a - r, p) * br
    return s % p

def W_det_fp(points, v, p, A, B):
    """Confluent determinant W_v from nets.tex eq(3.2), for admissible x."""
    act = [(i, vi) for i, vi in enumerate(v) if vi != 0]
    if not act:
        return 0
    m = [abs(vi) for _, vi in act]
    eps = [1 if vi > 0 else -1 for _, vi in act]
    u = sum(m)
    basis = basis_functions(u)
    rows = []
    for idx, (i, vi) in enumerate(act):
        x, y = points[i]
        Z = 2 * y % p
        if Z == 0:
            raise ZeroDivisionError("2-torsion in chart")
        b = [0] * m[idx]
        b[0] = y if eps[idx] > 0 else (-y) % p
        for h in range(1, m[idx]):
            if h == 1:
                Nc = (3 * x * x + A) % p
            elif h == 2:
                Nc = (3 * x) % p
            elif h == 3:
                Nc = 1
            else:
                Nc = 0
            s = Nc
            for j in range(1, h):
                s = (s - b[j] * b[h - j]) % p
            b[h] = eps[idx] * invp(Z, p) * s % p
        for h in range(m[idx]):
            row = []
            for (a, yf) in basis:
                row.append(series_f_fp(a, yf, x, b, h, p))
            rows.append(row)
    det = det_mod(rows, p)
    sumh = sum(mi * (mi - 1) // 2 for mi in m)
    sign = -1 if sumh % 2 else 1
    for idx, (i, vi) in enumerate(act):
        ex = m[idx] * u + sum(m[idx] * m[jdx] for jdx in range(idx + 1, len(act)))
        if eps[idx] < 0 and ex % 2:
            sign = -sign
    num = sign % p * det % p
    for idx, (i, vi) in enumerate(act):
        x, y = points[i]
        Z = 2 * y % p
        hi = m[idx] * (m[idx] - 1) // 2
        num = num * pow((-eps[idx] * Z) % p, hi, p) % p
    den = 1
    for ai in range(len(act)):
        for aj in range(ai + 1, len(act)):
            if eps[ai] == eps[aj]:
                i = act[ai][0]
                j = act[aj][0]
                diff = (points[j][0] - points[i][0]) % p
                if diff == 0:
                    return None
                den = den * pow(diff, m[ai] * m[aj], p) % p
    return num * invp(den, p) % p

def eds_W_list(N, Z, x, p, A, B):
    """Rank-one EDS W_n(P), n=0..N, via division polynomial recurrences."""
    W = [0] * (N + 1)
    if N >= 1:
        W[1] = 1
    if N >= 2:
        W[2] = Z % p
    if N == 0:
        return W
    # Scalar P_n(x) recurrence equivalents to pole-divisor toy's genP_fp
    Pval = [0] * (N + 1)
    if N >= 1:
        Pval[1] = 1
    if N >= 2:
        Pval[2] = 1
    if N >= 3:
        b4 = 2 * A % p
        b6 = 4 * B % p
        b8 = (-A * A) % p
        Pval[3] = (3 * pow(x, 4, p) + 3 * b4 * x * x + 3 * b6 * x + b8) % p
    if N >= 4:
        b4 = 2 * A % p
        b6 = 4 * B % p
        b8 = (-A * A) % p
        # P4 polynomial evaluated at x (coefficients low->high from toy)
        coeffs = [(b4 * b8 - b6 * b6) % p, (-b4 * b6) % p, 10 * b8 % p,
                  10 * b6 % p, 5 * b4 % p, 0, 2 % p]
        v = 0
        for c in reversed(coeffs):
            v = (v * x + c) % p
        Pval[4] = v
    F = Z * Z % p
    F2 = F * F % p
    for n in range(5, N + 1):
        if n % 2 == 1:
            k = (n - 1) // 2
            t1 = Pval[k + 2] * pow(Pval[k], 3, p) % p
            if k % 2 == 0:
                t1 = t1 * F2 % p
            t2 = Pval[k - 1] * pow(Pval[k + 1], 3, p) % p
            if k % 2 == 1:
                t2 = t2 * F2 % p
            Pval[n] = (t1 - t2) % p
        else:
            k = n // 2
            a = Pval[k + 2] * Pval[k - 1] % p * Pval[k - 1] % p
            b = Pval[k - 2] * Pval[k + 1] % p * Pval[k + 1] % p
            Pval[n] = Pval[k] * (a - b) % p
    for n in range(1, N + 1):
        if n <= 4:
            if n == 1:
                W[1] = 1
            elif n == 2:
                W[2] = Z % p
            elif n == 3:
                W[3] = Pval[3]
            elif n == 4:
                W[4] = Z % p * Pval[4] % p
        else:
            W[n] = Pval[n] * (Z % p if n % 2 == 0 else 1) % p
    return W

def pow_signed(a, e, p):
    a %= p
    if e >= 0:
        return pow(a, e, p)
    return pow(invp(a, p), -e, p)

def check_rank1_JT(env, plan, sample_us, xP_base=None):
    """
    Exact rank-one check: define tildeW_u = W_{sum u_l t_l}/J_T(u) and verify
    normalization axioms and Ward relation at small u.
    """
    p, Acur = env.p, env.Acur
    cols = plan['shifted_cols']
    tvals = [c['vec'][0] for c in cols]
    s = len(tvals)
    x, y = env.P
    Z = 2 * y % p
    basic = sample_us['basic']
    triples = sample_us['triples']
    zero = tuple([0] * s)
    needed = set([zero])
    for u in basic:
        needed.add(tuple(u))
        needed.add(tuple(-a for a in u))
    for (u, v, w) in triples:
        u = tuple(u); v = tuple(v); w = tuple(w)
        terms = [
            (tuple(u[i] + v[i] for i in range(s)), tuple(u[i] - v[i] for i in range(s)), w),
            (tuple(v[i] + w[i] for i in range(s)), tuple(v[i] - w[i] for i in range(s)), u),
            (tuple(w[i] + u[i] for i in range(s)), tuple(w[i] - u[i] for i in range(s)), v),
        ]
        for a, b, c in terms:
            needed.add(a); needed.add(b); needed.add(c)
    maxidx = 0
    for vec in needed:
        idx = abs(sum(vec[i] * tvals[i] for i in range(s)))
        maxidx = max(maxidx, idx)
    W = eds_W_list(maxidx, Z, x, p, Acur, env.Bcur)
    def Wold(vec):
        idx = sum(vec[i] * tvals[i] for i in range(s))
        sgn = 1
        if idx < 0:
            idx = -idx
            sgn = -1
        return (sgn * W[idx]) % p
    # values W_{t_l}, W_{t_i+t_j}
    Wcols = []
    for tv in tvals:
        Wcols.append(W[abs(tv)] if tv >= 0 else (-W[-tv]) % p)
    Wsums = {}
    for i in range(s):
        for j in range(i + 1, s):
            tv = tvals[i] + tvals[j]
            Wsums[(i, j)] = W[abs(tv)] if tv >= 0 else (-W[-tv]) % p
    def JT(u):
        sumu = sum(u)
        res = 1
        for i in range(s):
            Ai = 2 * u[i] * u[i] - u[i] * sumu
            res = res * pow_signed(Wcols[i], Ai, p) % p
        for i in range(s):
            for j in range(i + 1, s):
                res = res * pow_signed(Wsums[(i, j)], u[i] * u[j], p) % p
        return res
    def tildeW(u):
        val = Wold(u)
        j = JT(u)
        return val * invp(j, p) % p
    checks = 0
    fails = 0
    # axioms
    evecs = []
    for i in range(s):
        e = [0] * s
        e[i] = 1
        evecs.append(tuple(e))
    # W0=0
    checks += 1
    if tildeW(tuple([0] * s)) != 0:
        fails += 1
    # tilde W_{e_i}=1, tilde W_{e_i+e_j}=1, tilde W_{2e_i}=Z(t_i)
    for i in range(s):
        checks += 1
        if tildeW(evecs[i]) != 1:
            fails += 1
        e2 = list(evecs[i])
        e2[i] = 2
        Ri = env.vec_point(cols[i]['vec'])
        Zi = 2 * Ri[1] % p
        checks += 1
        if tildeW(tuple(e2)) != Zi:
            fails += 1
        # antisymmetry
        neg = tuple(-x for x in evecs[i])
        checks += 1
        if (tildeW(neg) + 1) % p != 0:
            fails += 1
    for i in range(s):
        for j in range(i + 1, s):
            v = list(evecs[i])
            v[j] += 1
            checks += 1
            if tildeW(tuple(v)) != 1:
                fails += 1
    # Ward relations
    for (u, v, w) in triples:
        u = tuple(u); v = tuple(v); w = tuple(w)
        upv = tuple(u[i] + v[i] for i in range(s))
        umv = tuple(u[i] - v[i] for i in range(s))
        vpw = tuple(v[i] + w[i] for i in range(s))
        vmw = tuple(v[i] - w[i] for i in range(s))
        wpu = tuple(w[i] + u[i] for i in range(s))
        wmu = tuple(w[i] - u[i] for i in range(s))
        lhs = (tildeW(upv) * tildeW(umv) % p * pow(tildeW(w), 2, p)
               + tildeW(vpw) * tildeW(vmw) % p * pow(tildeW(u), 2, p)
               + tildeW(wpu) * tildeW(wmu) % p * pow(tildeW(v), 2, p)) % p
        checks += 1
        if lhs != 0:
            fails += 1
    return {'checks': checks, 'fails': fails, 'max_old_index': maxidx}

def check_rank2_JT(env, plan, triples):
    p, Acur, Bcur = env.p, env.Acur, env.Bcur
    cols = plan['shifted_cols']
    tvecs = [c['vec'] for c in cols]
    s = len(tvecs)
    pts = [env.P, env.Q]
    evecs = []
    for i in range(s):
        e = [0] * s
        e[i] = 1
        evecs.append(tuple(e))
    # collect needed old vectors and W values
    Wcache = {}
    def Wold(vec):
        key = tuple(vec)
        if key not in Wcache:
            if key[0] == 0 and key[1] == 0:
                Wcache[key] = 0
            else:
                Wcache[key] = W_det_fp(pts, key, p, Acur, Bcur)
        return Wcache[key]
    def Tvec(u):
        a = sum(u[i] * tvecs[i][0] for i in range(s))
        b = sum(u[i] * tvecs[i][1] for i in range(s))
        return (a, b)
    Wcols = [Wold(tv) for tv in tvecs]
    if any(v is None for v in Wcols):
        return {'checks': 0, 'fails': 1, 'error': 'column W is None'}
    Wsums = {}
    for i in range(s):
        for j in range(i + 1, s):
            tv = (tvecs[i][0] + tvecs[j][0], tvecs[i][1] + tvecs[j][1])
            val = Wold(tv)
            if val is None:
                return {'checks': 0, 'fails': 1, 'error': 'sum W is None'}
            Wsums[(i, j)] = val
    def JT(u):
        sumu = sum(u)
        res = 1
        for i in range(s):
            Ai = 2 * u[i] * u[i] - u[i] * sumu
            res = res * pow_signed(Wcols[i], Ai, p) % p
        for i in range(s):
            for j in range(i + 1, s):
                res = res * pow_signed(Wsums[(i, j)], u[i] * u[j], p) % p
        return res
    def tildeW(u):
        tv = Tvec(u)
        val = Wold(tv)
        if val is None:
            return None
        return val * invp(JT(u), p) % p
    checks = 0
    fails = 0
    if tildeW(tuple([0] * s)) != 0:
        fails += 1
    checks += 1
    for i in range(s):
        val = tildeW(evecs[i])
        checks += 1
        if val != 1:
            fails += 1
        e2 = list(evecs[i]); e2[i] = 2
        Ri = env.vec_point(cols[i]['vec'])
        Zi = 2 * Ri[1] % p
        val = tildeW(tuple(e2))
        checks += 1
        if val != Zi:
            fails += 1
        neg = tuple(-x for x in evecs[i])
        val = tildeW(neg)
        checks += 1
        if val is None or (val + 1) % p != 0:
            fails += 1
    for i in range(s):
        for j in range(i + 1, s):
            v = list(evecs[i]); v[j] += 1
            val = tildeW(tuple(v))
            checks += 1
            if val != 1:
                fails += 1
    for (u, v, w) in triples:
        u = tuple(u); v = tuple(v); w = tuple(w)
        terms = [
            (tuple(u[i] + v[i] for i in range(s)), tuple(u[i] - v[i] for i in range(s)), w),
            (tuple(v[i] + w[i] for i in range(s)), tuple(v[i] - w[i] for i in range(s)), u),
            (tuple(w[i] + u[i] for i in range(s)), tuple(w[i] - u[i] for i in range(s)), v),
        ]
        lhs = 0
        ok = True
        for a, b, c in terms:
            va, vb, vc = tildeW(a), tildeW(b), tildeW(c)
            if va is None or vb is None or vc is None:
                ok = False
                break
            lhs = (lhs + va * vb % p * vc % p * vc % p) % p
        checks += 1
        if (not ok) or lhs != 0:
            fails += 1
    return {'checks': checks, 'fails': fails,
            'old_vectors_evaluated': len(Wcache)}

# ============================================================================
# Scenario driver
# ============================================================================

def factor_filter_effective(f):
    return f['const_flag'] is None

def make_triples(s, count=4):
    rng = random.Random(20261216 + s)
    out = []
    for _ in range(count):
        # small vectors with entries in {-1,0,1}
        def rv():
            return tuple(rng.choice([-1, 0, 1]) for _ in range(s))
        out.append((rv(), rv(), rv()))
    return out

def fmt_set(cols):
    e1 = [c['exp'] for c in cols if c['kind'] == 'e1']
    e2 = [c['exp'] for c in cols if c['kind'] == 'e2']
    return f"e1{e1}" + (f"+e2{e2}" if e2 else "")

def subset_label(canon, ordered):
    cols = canon['cols']
    e1 = [cols[ci]['exp'] for ci in ordered if cols[ci]['kind'] == 'e1']
    e2 = [cols[ci]['exp'] for ci in ordered if cols[ci]['kind'] == 'e2']
    return f"e1{e1}" + (f"+e2{e2}" if e2 else "")

def analyse_scenario(spec, do_rank_checks=True):
    name = spec['name']
    p, Acur, Bcur = spec['p'], spec['Acur'], spec['Bcur']
    P = spec['P']
    Q = spec.get('Q')
    rank = spec['rank']
    env = CurveEnv(p, Acur, Bcur, P, Q)
    r = env.r
    M = spec['M']
    assert M % r == 0 or M == r
    B, g, Y, d = spec['B'], spec['g'], spec['Y'], spec['d']
    k0, C, J = spec['k0'], spec['C'], spec['J']
    ceil_sqrtJ = math.isqrt(J)
    if ceil_sqrtJ * ceil_sqrtJ < J:
        ceil_sqrtJ += 1
    steps, A = build_chain(M, Y)
    t = len(steps)
    qlists = [quotient_list_for_step(b, Y) for b in steps]
    raw, term_meta = build_factors(rank, M, Y, B, g, d, k0, C, A, steps, qlists, None)
    canon = build_canonical(rank, raw, B, g, Y, k0, C, d)
    cols = canon['cols']
    ncols = len(cols)
    mand = plan_keep_indices(canon, rank)
    unshift_classes = column_classes(env, cols)
    # Baseline full plan
    all_ids = list(range(ncols))
    base_plan = build_plan(env, canon, raw, rank, all_ids, B, Y)
    assert base_plan is not None and base_plan.get('ok'), (name, base_plan)
    assert base_plan['recon_fail'] == 0
    # Subset search: all subsets containing mandatory columns
    optional = [i for i in range(ncols) if i not in mand]
    plans = []
    seen_sets = set()
    # canonical order key independent of keep order; use tuple keep sorted by canon id
    for mask in range(1 << len(optional)):
        keep = list(mand)
        for j, ci in enumerate(optional):
            if (mask >> j) & 1:
                keep.append(ci)
        key = tuple(sorted(keep))
        if key in seen_sets:
            continue
        seen_sets.add(key)
        pl = build_plan(env, canon, raw, rank, keep, B, Y)
        if pl.get('ok'):
            assert pl['recon_fail'] == 0
            m_raw = compute_metrics(pl, raw, term_meta, None, rank, Y, k0, ceil_sqrtJ, compute_J=True)
            m_eff = compute_metrics(pl, raw, term_meta, factor_filter_effective, rank, Y, k0, ceil_sqrtJ, compute_J=True)
            cls = column_classes(env, pl['shifted_cols'], None)
            pl['m_raw'] = m_raw
            pl['m_eff'] = m_eff
            pl['classes'] = cls
            pl['subset_key'] = key
            plans.append(pl)
        else:
            plans.append(pl)
    base_plan_full = [pl for pl in plans if pl.get('ok') and pl['subset_key'] == tuple(sorted(all_ids))][0]
    base_log_eff = base_plan_full['m_eff']['log2_cost']
    base_log_raw = base_plan_full['m_raw']['log2_cost']
    for pl in plans:
        if pl.get('ok'):
            pl['delta_eff'] = pl['m_eff']['log2_cost'] - base_log_eff
            pl['delta_raw'] = pl['m_raw']['log2_cost'] - base_log_raw
    return {
        'spec': spec, 'env': env, 'r': r, 'steps': steps, 'A': A, 'qlists': qlists,
        'raw': raw, 'term_meta': term_meta, 'canon': canon, 'mand': mand,
        'unshift_classes': unshift_classes, 'base_plan': base_plan_full,
        'plans': plans, 'ceil_sqrtJ': ceil_sqrtJ, 't': t
    }

# ============================================================================
# Random vs structured collision/compression statistics
# ============================================================================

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

def scalar_columns_for_rank1(r, M, B, g, Y, d, k0, C, J):
    """Build canonical columns and greedy shifts purely modulo r (rank 1)."""
    steps, A = build_chain(M, Y)
    qlists = [quotient_list_for_step(b, Y) for b in steps]
    raw, term_meta = build_factors(1, M, Y, B, g, d, k0, C, A, steps, qlists, None)
    canon = build_canonical(1, raw, B, g, Y, k0, C, d)
    cols = canon['cols']
    # unshifted collision stats residues mod r
    residues = [c['vec'][0] % r for c in cols]
    unshift_neg_pairs = 0
    unshift_eq_pairs = 0
    for i in range(len(residues)):
        for j in range(i + 1, len(residues)):
            if residues[i] == residues[j]:
                unshift_eq_pairs += 1
            if (residues[i] + residues[j]) % r == 0:
                unshift_neg_pairs += 1
    # greedy shift validity mod r
    used = {residues[0]}
    shifts = [0]
    ok = True
    shift_needed = 0
    for pos in range(1, len(cols)):
        j1 = pos + 1
        # column residue from unshifted column vec mod r plus c
        base = cols[pos]['vec'][0] % r
        chosen = None
        for c in range(0, 2 * j1):
            val = (base + c) % r
            if val != 0 and val not in used and ((-val) % r not in used):
                chosen = c
                break
        if chosen is None:
            ok = False
            break
        if chosen:
            shift_needed += 1
        shifts.append(chosen)
        used.add((base + chosen) % r)
    return {'ncols': len(cols), 'residues': residues,
            'eq_pairs': unshift_eq_pairs, 'neg_pairs': unshift_neg_pairs,
            'ok': ok, 'shift_needed': shift_needed, 'shifts': shifts}

# ============================================================================
# MAIN OUTPUT
# ============================================================================

def banner(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)

banner("C10 IDEA 18 TOY: JOINT ELLIPTIC-NET COLUMN PLANNING (EXACT SMALL-SCALE)")
print("Official TeX: nets.tex (Sec.3), search.tex (Sec.4), tate.tex (Sec.5),\n"
      "lifting.tex (Sec.7), arithmetic.tex (Sec.8), cost.tex (Sec.10).")
print("Deterministic; runtime printed at end. No O(n^(1/3)) or ECDLP claim.")

# ----------------------------------------------------------------------------
# Section 0: exact chain extraction / known identities summary
# ----------------------------------------------------------------------------
banner("0. EXACT SECTION 4/3 EXTRACTION AND TEST-FIXTURE SANITY")
print("""
Columns in search.tex Sec.4.3:
  keep first column e_1;
  ordinary columns B^l e_1 (base-Y digit place r of endpoint multiplier * base-B
    input digit place p, l=g*r+p, retaining convolution without carries);
  if needed rank-2 quotient columns Y^s e_2 (s = quotient shift);
  shift each column j>=2 by c_j e_1, c_j in {0,...,2j-1}, avoiding O and all
  previous points/negatives (at most 2j-1 exclusions), and subtract c_j times
  its coefficient from the coefficient of column e_1.
Change of variables (search.tex (4.4)-(4.5)):
  W_{Tv}=J_T(v) tildeW_v, J_T(v)=prod_l W_{t_l}^{A_l(v)} prod_{i<j} W_{t_i+t_j}^{v_i v_j},
  C_{b,Tv}=J_T(v)^{b^2-1} tildeC_{b,v}; A_l(v)=2v_l^2-v_l sum_m v_m.
Branch count (tate.tex (5.3)): 2^s, W_eps(S)=D(S)^{e0} prod_i (y_i-Y_i^{-eps_i})/(Y_i^{eps_i}-Y_i^{-eps_i}).
e0=h0 H_W^2+(H_C+2)^2 sum b_nu^2; K>=max(4Y^2,128 s^2(e0+1)).
Nominal proxies used below:
  N_nom=1+3K (r0=J0=1,E_*=0 in N=1+E_*+3 K r0 J0; declared proxy),
  W_nom=3*s(s+1) (column-dependent positivity pairs: s theta + s(s-1)/2 pair
                  bases and s J_T + s(s-1)/2 pair normalizers, J0-proxy=1),
  cost_proxy=2^s * (K^4+N K+N^3+K+N) * W_nom; log2 reported.
Exact small-multiple identities (no unknown logs):
  W_e=1, W_{2e}=Z_1, C_{1,v}=1, W_{-v}=-W_v, C_{b,-v}=C_{b,v},
  W_{Mv+e}=W_e=1 for any odd annihilator M of the base points, and
  W_{Mv+2e}=W_{2e}=Z_1 if a middle coefficient A_j+A_{j+1}=M.
""")

# Define scenarios
scenarios = [
    {
        'name': 'F13_order_compact',
        'desc': 'Example 3.3 curve E/F13, P=(4,2), r=9; rank-1 order query, B=5,d=2,k0=2,C=25,J=4',
        'p': 13, 'Acur': 1, 'Bcur': 1, 'P': (4, 2), 'Q': None, 'rank': 1,
        'M': 9, 'B': 5, 'g': 1, 'Y': 5, 'd': 2, 'k0': 2, 'C': 25, 'J': 4,
    },
    {
        'name': 'F101_order_paper_stress',
        'desc': 'T101 E/F101 y^2=x^3+59x+6, P=(78,4), r=107; rank-1 order-phase center A=107,k0=2,B=17,d=6',
        'p': 101, 'Acur': 59, 'Bcur': 6, 'P': (78, 4), 'Q': None, 'rank': 1,
        'M': 107, 'B': 17, 'g': 1, 'Y': 17, 'd': 6, 'k0': 2, 'C': 107 * 17 * 17, 'J': 1,
    },
    {
        'name': 'F13_search_compact',
        'desc': 'Example 3.3 curve E/F13, P=(4,2), Q=2P=(8,1), r=9; rank-2 search, B=5,d=2,k0=1,C=0,J=4',
        'p': 13, 'Acur': 1, 'Bcur': 1, 'P': (4, 2), 'Q': (8, 1), 'rank': 2,
        'M': 9, 'B': 5, 'g': 1, 'Y': 5, 'd': 2, 'k0': 1, 'C': 0, 'J': 4,
    },
    {
        'name': 'F101_search_paper',
        'desc': 'T101 E/F101, P=(78,4) r=107, Q=[53]P; rank-2 search, B=17,d=6,k0=1,C=51,J=4',
        'p': 101, 'Acur': 59, 'Bcur': 6, 'P': (78, 4), 'Q': pmul(53, (78, 4), 101, 59), 'rank': 2,
        'M': 107, 'B': 17, 'g': 1, 'Y': 17, 'd': 6, 'k0': 1, 'C': 51, 'J': 4,
    },
    {
        'name': 'F1009_order_paper',
        'desc': 'E/F1009 y^2=x^3+x+1, P=(0,1) r=517; rank-1, B=17,d=7,k0=1,C=340,J=4',
        'p': 1009, 'Acur': 1, 'Bcur': 1, 'P': (0, 1), 'Q': None, 'rank': 1,
        'M': 517, 'B': 17, 'g': 1, 'Y': 17, 'd': 7, 'k0': 1, 'C': 340, 'J': 4,
    },
    {
        'name': 'F1009_search_paper',
        'desc': 'E/F1009, P=(0,1) r=517, Q=[342]P; rank-2 search, B=17,d=7,k0=1,C=340,J=4',
        'p': 1009, 'Acur': 1, 'Bcur': 1, 'P': (0, 1), 'Q': pmul(342, (0, 1), 1009, 1), 'rank': 2,
        'M': 517, 'B': 17, 'g': 1, 'Y': 17, 'd': 7, 'k0': 1, 'C': 340, 'J': 4,
    },
]

print("Test fixtures:")
for s in scenarios:
    env = CurveEnv(s['p'], s['Acur'], s['Bcur'], s['P'], s.get('Q'))
    assert on_curve(s['P'], s['p'], s['Acur'], s['Bcur'])
    if s.get('Q') is not None:
        assert on_curve(s['Q'], s['p'], s['Acur'], s['Bcur'])
    # verify Q is stated multiple for fixtures
    if s.get('Q') is not None:
        # find log small
        found = None
        R = None
        for xx in range(1, env.r):
            R = padd(R, s['P'], s['p'], s['Acur']) if R is not None else s['P']
            if R == s['Q']:
                found = xx
                break
        print(f"  {s['name']}: p={s['p']} r={env.r} P={s['P']} Q={s['Q']} log_Q={found}  ({s['desc']})")
    else:
        print(f"  {s['name']}: p={s['p']} r={env.r} P={s['P']} rank1  ({s['desc']})")

# Example 3.3 chain check
steps_ex, A_ex = build_chain(9, 5)
print(f"\nChain extractor check M=9,Y=5: steps={steps_ex}, endpoints={A_ex}; "
      f"quotients per step={[quotient_list_for_step(b,5) for b in steps_ex]}")

# ----------------------------------------------------------------------------
# Section 1: per-scenario canonical structure, collisions, plans
# ----------------------------------------------------------------------------
results = {}
for spec in scenarios:
    name = spec['name']
    res = analyse_scenario(spec)
    results[name] = res
    env = res['env']
    canon = res['canon']
    cols = canon['cols']
    raw = res['raw']
    tm = res['term_meta']
    spec = res['spec']
    B, g, Y, d, k0, C, J = spec['B'], spec['g'], spec['Y'], spec['d'], spec['k0'], spec['C'], spec['J']
    banner(f"1. SCENARIO {name}: {spec['desc']}")
    print(f"curve: p={env.p}, y^2=x^3+{env.Acur}x+{env.Bcur}; ord(P)={env.r}; rank={spec['rank']}")
    print(f"params: B={B}, g={g}, Y={Y}, d={d}, a_paper?; k0={k0}, C={C}, J={J}, ceil(sqrtJ)={res['ceil_sqrtJ']}, M={spec['M']}")
    print(f"chain: steps b_j={res['steps']}")
    print(f"       endpoints A_j={res['A']} (t={res['t']}, raw h0=2t-1={2*res['t']-1})")
    for j, q in enumerate(res['qlists']):
        print(f"  term j={j}: step={res['steps'][j]}, quotient factors (beta,shift)={q}, h1={len(q)}, sum beta^2={sum(b*b for b,s in q)}")
    print(f"canonical columns ({len(cols)}): {fmt_set(cols)}")
    print(f"  e1 column count={len(canon['Ls'])} Ls={canon['Ls']}, e2 count={len(canon['Ss'])} Ss={canon['Ss']}")
    print(f"  input base-B digit positions/c_digits: {canon['Pin']} (center C={C}, k0={k0})")
    # raw factor table summary
    h0_raw_terms = []
    for j in range(res['t']):
        h0 = sum(raw[fid]['mult'] for fid in tm[j]['ordinary_ids'])
        h0_raw_terms.append(h0)
    eff_factors = [f for f in raw if f['const_flag'] is None]
    h0_eff_terms = []
    for j in range(res['t']):
        h0 = sum(raw[fid]['mult'] for fid in tm[j]['ordinary_ids'] if raw[fid]['const_flag'] is None)
        h0_eff_terms.append(h0)
    print(f"raw ordinary factor count per term: {h0_raw_terms}; effective after W_e=1/Z1 constants: {h0_eff_terms}")
    print(f"constant-one factors removed: {[f['label'] for f in raw if f['const_flag']=='one']}")
    print(f"constant-Z1 factors removed: {[f['label'] for f in raw if f['const_flag']=='Z1']}")
    # required index symbolic classes
    old_forms = {}
    for f in raw:
        key = tuple(tuple(c) for c in f['old_vec'])
        old_forms.setdefault(key, []).append((f['id'], f['kind'], f['term'], f['label'], f['mult']))
    repeated = sum(1 for v in old_forms.values() if sum(x[4] for x in v) > 1)
    print(f"symbolic old-index vector forms: {len(old_forms)} distinct among {len(raw)} factor records; repeated-form classes={repeated}")
    # quotient overlap stats: count repeated (beta,shift) across terms
    qcounts = {}
    for j, q in enumerate(res['qlists']):
        for pair in q:
            qcounts.setdefault(pair, []).append(j)
    overlaps = {k: v for k, v in qcounts.items() if len(v) > 1}
    print(f"quotient factor types shared across chain terms: {overlaps}")
    # unshifted column collision classes
    uc = res['unshift_classes']
    print(f"unshifted canonical column points: zero={uc['zero']}, distinct x={uc['x_classes']}/{len(cols)}, "
          f"equal_point_pairs={uc['equal_point_pairs']}, negation_pairs={uc['negation_pairs']}, "
          f"x-collision classes={uc['x_collision_classes']}")
    # baseline plan summary
    bp = res['base_plan']
    print(f"baseline full shifted plan: shifts={bp['shifts']}, candidate tests={bp['cand_tests']}, "
          f"point adds={bp['point_adds']}, prev checks={bp['prev_checks']}, recon_fail={bp['recon_fail']}")
    print(f"  shifted column classes: zero={bp['classes']['zero']}, distinct x={bp['classes']['x_classes']}/{bp['s']}, "
          f"neg/equal pairs={bp['classes']['negation_pairs']}/{bp['classes']['equal_point_pairs']}")
    # plan table
    print("\n  Plans (subset search over all subsets containing mandatory columns):")
    print("  " + f"{'plan':<28}{'s':>2} {'br':>3} {'H_W':>6} {'H_C':>4} {'h0':>2} {'h1':>2} {'e0':>12} {'K':>14} {'log2proxy':>10} {'delta':>8} {'HJ':>9} {'shiftsum':>8} {'cand':>4} {'ok':>3}")
    plans = res['plans']
    ok_plans = [pl for pl in plans if pl.get('ok')]
    # sort by subset key for stable print
    ok_plans.sort(key=lambda pl: (pl['s'], pl['subset_key']))
    for pl in ok_plans:
        m = pl['m_eff']
        rawm = pl['m_raw']
        lbl = subset_label(canon, pl['keep'])
        print("  " + f"{lbl:<28}{pl['s']:>2} {m['branches']:>3} {m['H_W']:>6} {m['H_C']:>4} "
              f"{m['h0_max']:>2} {m['h1_max']:>2} {m['e0']:>12} {m['K']:>14} "
              f"{m['log2_cost']:>10.3f} {pl['delta_eff']:>+8.3f} {m['H_J']:>9} "
              f"{sum(pl['shifts']):>8} {pl['cand_tests']:>4} {'yes':>3}")
        # store raw metrics summary not all printed
    failed = [pl for pl in plans if not pl.get('ok')]
    if failed:
        print(f"  failed plans (no admissible shift in 0..2j-1): {len(failed)}")
        for pl in failed[:5]:
            print(f"    failed s={pl['s']} keep={pl['keep']} reason={pl.get('reason')}")
    # raw vs effective baseline summary
    br = res['base_plan']['m_raw']
    be = res['base_plan']['m_eff']
    print(f"\n  baseline full plan RAW metrics: s={br['s']} H_W={br['H_W']} H_C={br['H_C']} h0={br['h0_max']} "
          f"e0={br['e0']} K={br['K']} N_nom={br['N_nom']} W_nom={br['W_nom']} log2cost={br['log2_cost']:.3f}")
    print(f"  baseline full plan EFF metrics: s={be['s']} H_W={be['H_W']} H_C={be['H_C']} h0={be['h0_max']} "
          f"e0={be['e0']} K={be['K']} N_nom={be['N_nom']} W_nom={be['W_nom']} log2cost={be['log2_cost']:.3f}")
    # best / worst / losing reductions / winning reductions
    best = min(ok_plans, key=lambda pl: pl['m_eff']['log2_cost'])
    worst = max(ok_plans, key=lambda pl: pl['m_eff']['log2_cost'])
    print(f"  best EFF plan: {subset_label(canon,best['keep'])} s={best['s']} delta={best['delta_eff']:+.3f} bits "
          f"(H_W={best['m_eff']['H_W']}, H_C={best['m_eff']['H_C']}, K={best['m_eff']['K']})")
    print(f"  worst EFF plan: {subset_label(canon,worst['keep'])} s={worst['s']} delta={worst['delta_eff']:+.3f} bits "
          f"(H_W={worst['m_eff']['H_W']}, H_C={worst['m_eff']['H_C']}, K={worst['m_eff']['K']})")
    losing_reductions = [pl for pl in ok_plans if pl['s'] < len(cols) and pl['delta_eff'] > 0]
    winning_reductions = [pl for pl in ok_plans if pl['s'] < len(cols) and pl['delta_eff'] < 0]
    print(f"  rank-reducing plans: winners={len(winning_reductions)}, losers={len(losing_reductions)} (vs full baseline, EFF factors)")
    # pick explicit losing single-column drop if any, else worst reduction
    if losing_reductions:
        losing_reductions.sort(key=lambda pl: -pl['delta_eff'])
        ctrl = losing_reductions[0]
        print(f"  LOSING-MERGE CONTROL: {subset_label(canon,ctrl['keep'])} s={ctrl['s']} branches={ctrl['m_eff']['branches']} "
              f"H_W {be['H_W']}->{ctrl['m_eff']['H_W']}, H_C {be['H_C']}->{ctrl['m_eff']['H_C']}, "
              f"e0 {be['e0']}->{ctrl['m_eff']['e0']}, K {be['K']}->{ctrl['m_eff']['K']}, "
              f"proxy delta={ctrl['delta_eff']:+.3f} bits")
    else:
        print("  LOSING-MERGE CONTROL: none in this scenario (all reductions win or fail under nominal proxy)")
    if winning_reductions:
        winning_reductions.sort(key=lambda pl: pl['delta_eff'])
        win = winning_reductions[0]
        print(f"  WINNING-REDUCTION: {subset_label(canon,win['keep'])} s={win['s']} branches={win['m_eff']['branches']} "
              f"H_W {be['H_W']}->{win['m_eff']['H_W']}, H_C {be['H_C']}->{win['m_eff']['H_C']}, "
              f"e0 {be['e0']}->{win['m_eff']['e0']}, K {be['K']}->{win['m_eff']['K']}, "
              f"proxy delta={win['delta_eff']:+.3f} bits")
    # store for later exact checks
    res['best_plan'] = best
    res['worst_plan'] = worst
    res['winning_reductions'] = winning_reductions
    res['losing_reductions'] = losing_reductions

# ----------------------------------------------------------------------------
# Section 2: exact normalization identity checks
# ----------------------------------------------------------------------------
banner("2. EXACT CHANGE-OF-NET NORMALIZATION CHECKS (S_k(N), J_T, W_eps)")

def plan_short_label(canon, plan):
    return subset_label(canon, plan['keep'])

# Rank-2 exact checks on F13_search_compact (small columns)
res = results['F13_search_compact']
env = res['env']
canon = res['canon']
check_plans = [('baseline_full', res['base_plan'])]
if res['winning_reductions']:
    check_plans.append(('winner', min(res['winning_reductions'], key=lambda p: p['delta_eff'])))
if res['losing_reductions']:
    check_plans.append(('loser', max(res['losing_reductions'], key=lambda p: p['delta_eff'])))
# add the minimal-s admissible plan if not included
min_s_plan = min([p for p in res['plans'] if p.get('ok')], key=lambda p: (p['s'], p['subset_key']))
if all(pp['subset_key'] != min_s_plan['subset_key'] for _, pp in check_plans):
    check_plans.append(('min_s', min_s_plan))
print(f"Rank-2 exact checks on E/F13 Example 3.3 (P=(4,2), Q=2P=(8,1), order 9):")
for label, pl in check_plans:
    triples = make_triples(pl['s'], count=4)
    # keep triples small enough; use entries in {-1,0,1}
    chk = check_rank2_JT(env, pl, triples)
    print(f"  {label:<14} s={pl['s']} plan={plan_short_label(canon,pl)} shifts={pl['shifts']} -> "
          f"checks={chk['checks']}, fails={chk['fails']}, old W evaluations={chk.get('old_vectors_evaluated','?')}, "
          f"J_T bases={pl['s']*(pl['s']+1)//2}")

# Rank-1 exact checks on F13_order_compact and F101_search? rank1 summaries
for nm in ['F13_order_compact', 'F101_order_paper_stress']:
    res = results[nm]
    env = res['env']
    canon = res['canon']
    print(f"\nRank-1 exact checks on {nm} (p={env.p}, r={env.r}):")
    cand_plans = [('baseline_full', res['base_plan'])]
    if res['winning_reductions']:
        cand_plans.append(('winner', min(res['winning_reductions'], key=lambda p: p['delta_eff'])))
    if res['losing_reductions']:
        cand_plans.append(('loser', max(res['losing_reductions'], key=lambda p: p['delta_eff'])))
    min_s_plan = min([p for p in res['plans'] if p.get('ok')], key=lambda p: (p['s'], p['subset_key']))
    if all(pp['subset_key'] != min_s_plan['subset_key'] for _, pp in cand_plans):
        cand_plans.append(('min_s', min_s_plan))
    for label, pl in cand_plans:
        s = pl['s']
        # construct basic and ward triples small
        basic = []
        for i in range(s):
            e = [0] * s; e[i] = 1; basic.append(tuple(e))
            e2 = [0] * s; e2[i] = -1; basic.append(tuple(e2))
            e2 = [0] * s; e2[i] = 2; basic.append(tuple(e2))
        for i in range(s):
            for j in range(i + 1, s):
                e = [0] * s; e[i] = 1; e[j] = 1; basic.append(tuple(e))
        triples = make_triples(s, count=3)
        chk = check_rank1_JT(env, pl, {'basic': basic, 'triples': triples})
        print(f"  {label:<14} s={s} plan={plan_short_label(canon,pl)} shifts={pl['shifts']} -> "
              f"checks={chk['checks']}, fails={chk['fails']}, max old index={chk['max_old_index']}, "
              f"J_T bases={s*(s+1)//2}")

# ----------------------------------------------------------------------------
# Section 3: collision / compression laws: random vs structured
# ----------------------------------------------------------------------------
banner("3. COLLISION / COMPRESSION LAWS: RANDOM VS STRUCTURED PARAMETERS")
print("""
Deterministic negation law: in an odd-order cyclic group, x([t]P)=x([-t]P), so
column points form x-classes {t,-t}; a column is inadmissible iff t=0 or its
class was already used.  Column j tries 2j consecutive shifts; each of the at
most 2j-1 forbidden classes excludes at most one c mod r, so success is
guaranteed whenever r>2j-1.  Collisions among distinct columns therefore need
a modular relation (e.g. r | B^m +/- 1 or a rank-2 cross relation involving log Q).
""")
# 3a. Random primes versus structured modulus r | B^m +/- 1, abstract rank-1
print("3a. Rank-1 canonical-column collisions: structured vs random odd moduli")
print("    Params B=17,d=4,k0=4,C=0,J=1,g=1,Y=17, M=r (chain depends on r).")
Bcha, gcha, Ycha, dcha, k0cha, Ccha = 17, 1, 17, 4, 4, 0
# structured r = (17^4+1)/2 = 41761, 17^4 = -1 mod r
r_struct = (Bcha ** 4 + 1) // 2
assert is_prime(r_struct) and pow(Bcha, 4, r_struct) == r_struct - 1
struct_stat = scalar_columns_for_rank1(r_struct, r_struct, Bcha, gcha, Ycha, dcha, k0cha, Ccha, 1)
print(f"  structured r={r_struct} (17^4 = -1 mod r): ncols={struct_stat['ncols']}, "
      f"unshifted equal/neg pairs={struct_stat['eq_pairs']}/{struct_stat['neg_pairs']}, "
      f"greedy ok={struct_stat['ok']}, columns shifted={struct_stat['shift_needed']}, shifts={struct_stat['shifts']}")
# random primes in same size range
rng = random.Random(20261216)
rands = []
tries = 0
while len(rands) < 24 and tries < 50000:
    tries += 1
    x = rng.randrange(20000, 83000) | 1
    if is_prime(x):
        # require M=r<Y^d=83521 and r>2*s approx; no extra
        rands.append(x)
rand_stats = [scalar_columns_for_rank1(rr, rr, Bcha, gcha, Ycha, dcha, k0cha, Ccha, 1) for rr in rands]
print(f"  random primes: {len(rand_stats)} samples, ncols range="
      f"{min(s['ncols'] for s in rand_stats)}..{max(s['ncols'] for s in rand_stats)}, "
      f"unshifted collisions total equal/neg={sum(s['eq_pairs'] for s in rand_stats)}/"
      f"{sum(s['neg_pairs'] for s in rand_stats)}, "
      f"columns shifted total={sum(s['shift_needed'] for s in rand_stats)}/, "
      f"greedy failures={sum(1 for s in rand_stats if not s['ok'])}")
# structured B=5, r=313: 5^4 = -1 mod 313
r_struct2 = 313
assert is_prime(r_struct2) and pow(5, 4, r_struct2) == r_struct2 - 1
stat2 = scalar_columns_for_rank1(r_struct2, r_struct2, 5, 1, 5, 4, 4, 0, 1)
print(f"  structured B=5, r=313 (5^4=-1): ncols={stat2['ncols']}, eq/neg pairs="
      f"{stat2['eq_pairs']}/{stat2['neg_pairs']}, shifted={stat2['shift_needed']}, ok={stat2['ok']}, shifts={stat2['shifts']}")
# 3b. Rank-2 random log x shifts on fixed canonical columns (scalar cyclic model)
print("\n3b. Rank-2 random target log x in cyclic group Z/rZ: shift behaviour on canonical columns")
def rank2_shift_stats_mod(r, canon_cols, xlog, ntrials=80, seed=12345):
    rng = random.Random(seed)
    xs = [xlog] + [rng.randrange(r) for _ in range(ntrials - 1)]
    tot_shift_need = 0
    tot_shift_sum = 0
    max_shift_sum = 0
    fails = 0
    for x in xs:
        residues = []
        for col in canon_cols:
            a, b = col['vec']
            residues.append((a + b * x) % r)
        used = {residues[0]}
        shifts = [0]
        ok = True
        for pos in range(1, len(canon_cols)):
            base = residues[pos]
            chosen = None
            for c in range(0, 2 * (pos + 1)):
                val = (base + c) % r
                if val != 0 and val not in used and ((-val) % r not in used):
                    chosen = c
                    break
            if chosen is None:
                ok = False
                break
            shifts.append(chosen)
            used.add((base + chosen) % r)
        if not ok:
            fails += 1
        else:
            tot_shift_need += sum(1 for c in shifts if c != 0)
            tot_shift_sum += sum(shifts)
            max_shift_sum = max(max_shift_sum, sum(shifts))
    return {'trials': len(xs), 'avg_shifted_cols': tot_shift_need / len(xs),
            'avg_shift_sum': tot_shift_sum / len(xs), 'max_shift_sum': max_shift_sum,
            'fails': fails}

for nm in ['F13_search_compact', 'F101_search_paper', 'F1009_search_paper']:
    res = results[nm]
    env = res['env']
    canon = res['canon']
    # actual log fixture
    xlog = None
    R = None
    for xx in range(1, env.r):
        R = padd(R, env.P, env.p, env.Acur) if R is not None else env.P
        if R == env.Q:
            xlog = xx
            break
    st = rank2_shift_stats_mod(env.r, canon['cols'], xlog, ntrials=100, seed=777 + len(nm))
    # also greedy shift count on actual fixture baseline
    bp = res['base_plan']
    print(f"  {nm}: r={env.r}, s_canon={len(canon['cols'])}, fixture x={xlog} baseline shifts={bp['shifts']} "
          f"(shifted cols={sum(1 for c in bp['shifts'] if c)}); random 100 x: avg shifted cols="
          f"{st['avg_shifted_cols']:.2f}, avg sum shifts={st['avg_shift_sum']:.2f}, "
          f"max sum={st['max_shift_sum']}, failures={st['fails']}")

# 3d. Actual small random curves: sample point orders and canonical column collisions
print("\n3d. Actual random small curves vs structured example: canonical rank-1 column collisions")
def factor_int(n):
    fs = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            fs.append(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        fs.append(n)
    return fs

def group_order_bruteforce(p, A, B):
    N = 1
    for x in range(p):
        rhs = (x * x * x + A * x + B) % p
        if rhs == 0:
            N += 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            N += 2
    return N

def exact_point_order(P, p, A, N):
    o = N
    for q in factor_int(N):
        while o % q == 0 and pmul(o // q, P, p, A) is None:
            o //= q
    return o

rngc = random.Random(424242)
actual_rows = []
actual_trials = 12
pvals = [101, 101, 101, 101, 101, 101, 1009, 1009, 1009, 1009, 1009, 1009]
for idxp, pp in enumerate(pvals):
    # square root table for simple point sampling
    sq = {}
    for y in range(pp):
        sq[(y * y) % pp] = y
    for attempt in range(200):
        A = rngc.randrange(pp)
        Bc = rngc.randrange(pp)
        if (4 * A ** 3 + 27 * Bc * Bc) % pp == 0:
            continue
        # pick a random affine point
        P0 = None
        for x in range(pp):
            xx = (x + rngc.randrange(pp)) % pp
            rhs = (xx ** 3 + A * xx + Bc) % pp
            if rhs in sq:
                P0 = (xx, sq[rhs])
                break
        if P0 is None:
            continue
        N = group_order_bruteforce(pp, A, Bc)
        ordP = exact_point_order(P0, pp, A, N)
        # extract odd-order point
        v2 = 0
        tmp = ordP
        while tmp % 2 == 0:
            tmp //= 2
            v2 += 1
        rodd = tmp
        if rodd <= 1:
            continue
        Podd = pmul(1 << v2, P0, pp, A)
        if Podd is None:
            continue
        # choose B=5,g=1,Y=5,d minimal with 5^d > 2*rodd (M=rodd)
        d5 = 1
        while 5 ** d5 <= rodd:
            d5 += 1
        st = scalar_columns_for_rank1(rodd, rodd, 5, 1, 5, d5, 2, 0, 1)
        actual_rows.append((pp, A, Bc, rodd, d5, st))
        break
print(f"  sampled {len(actual_rows)} random curves/point odd orders (p in 101,1009; B=5,k0=2,C=0):")
print(f"    total canonical columns={sum(r[5]['ncols'] for r in actual_rows)}, "
      f"unshifted equal/neg pairs={sum(r[5]['eq_pairs'] for r in actual_rows)}/"
      f"{sum(r[5]['neg_pairs'] for r in actual_rows)}, "
      f"columns shifted={sum(r[5]['shift_needed'] for r in actual_rows)}, "
      f"failures={sum(1 for r in actual_rows if not r[5]['ok'])}")
print("    per-curve (p, r, d5, ncols, eq, neg, shifted): " +
      "; ".join(f"({r[0]},{r[3]},{r[4]}:{r[5]['ncols']},{r[5]['eq_pairs']},{r[5]['neg_pairs']},{r[5]['shift_needed']})"
                for r in actual_rows))

# 3c. Symbolic overlap / repeated-index law check for required factor points over digit samples
print("\n3c. Required old-index equality/negation classes on actual curves (small digit sample)")
for nm in ['F13_order_compact', 'F13_search_compact', 'F101_order_paper_stress', 'F101_search_paper', 'F1009_search_paper']:
    res = results[nm]
    spec = res['spec']
    env = res['env']
    raw = res['raw']
    B, k0, Y = spec['B'], spec['k0'], spec['Y']
    # digit sample: x_j in {-1,0,1} with sum squares <= min(J,2)? include small
    digit_vectors = []
    if k0 == 1:
        digit_vectors = [(-1,), (0,), (1,)]
    else:
        for a in (-1, 0, 1):
            for b in (-1, 0, 1):
                if a * a + b * b <= 2:
                    digit_vectors.append((a, b))
    # count occurrences, affine-duplicate classes, actual point classes
    occ = 0
    point_classes_per_digit = {}
    zero_occ = 0
    neg_pairs_total = 0
    eq_pairs_total = 0
    for x in digit_vectors:
        pts = []
        for f in raw:
            occ += f['mult']
            # evaluate old vec
            vals = []
            for comp in f['old_vec']:
                val = comp[0] + sum(comp[1 + j] * x[j] for j in range(k0))
                vals.append(val)
            vals[0] %= env.r
            if len(vals) == 2:
                vals[1] %= env.r
                Ppt = env.vec_point(tuple(vals))
            else:
                Ppt = pmul(vals[0], env.P, env.p, env.Acur)
            if Ppt is None:
                zero_occ += f['mult']
            pts.append((Ppt, f['mult']))
        # collapse x classes with multiplicity
        xmap = {}
        for Ppt, mult in pts:
            if Ppt is None:
                continue
            xmap[Ppt[0]] = xmap.get(Ppt[0], 0) + mult
        point_classes_per_digit[x] = (len(xmap), sum(xmap.values()))
        # count pair collisions weighted multip
        keys = list(xmap.keys())
        for i in range(len(keys)):
            for j in range(i + 1, len(keys)):
                neg_pairs_total += xmap[keys[i]] * xmap[keys[j]]
    avg_classes = sum(v[0] for v in point_classes_per_digit.values()) / len(point_classes_per_digit)
    print(f"  {nm}: k0={k0}, digit sample size={len(digit_vectors)}, factor occurrences={occ}, "
          f"zero-point occurrences={zero_occ}, avg distinct x-classes per digit vector={avg_classes:.2f}")

# ----------------------------------------------------------------------------
# Section 4: generic large-order height blow-up law + cost accounting summary
# ----------------------------------------------------------------------------
banner("4. GENERIC LARGE-ORDER MERGE COST LAW AND COST ACCOUNTING")
print("""
Exact integer-vector identity for dropping a canonical e1 column B^l e_1:
  B^l e_1 = B^{l-e} * (B^e e_1)  (e largest kept exponent <= l),
so no discrete log is used.  The coefficient on the surviving column gains a
factor B^{l-e}.  Dropping e2 shift Y^s e_2 into Y^t e_2 gives factor Y^{s-t}.
If a generic coefficient contributing to H_W or H_C is nonzero at the dropped
place, its l1 contribution grows by B^{l-e} (resp. Y^{s-t}); with B>=3 and
s>1 the paper bound K=max(4Y^2,128 s^2(e0+1)) therefore grows by about
B^{2(l-e)}*((s-1)/s)^2 >> 1 while branches only halve (2^s -> 2^{s-1}).
""")
# Summarise best/worst/control rows across scenarios
print("Summary table across scenarios (baseline full EFF vs best EFF vs worst EFF):")
print(f"{'scenario':<24} {'s0':>2} {'sbest':>5} {'d_best':>7} {'ctrl_s':>6} {'ctrl_d':>7} {'ctrl?':>5}")
for nm in [s['name'] for s in scenarios]:
    res = results[nm]
    canon = res['canon']
    be = res['base_plan']['m_eff']
    best = res['best_plan']
    worst = res['worst_plan']
    # choose explicit losing control if any else worst
    ctrl = max(res['losing_reductions'], key=lambda p: p['delta_eff']) if res['losing_reductions'] else worst
    ctrl_d = ctrl['delta_eff'] if ctrl else 0.0
    print(f"{nm:<24} {len(canon['cols']):>2} {best['s']:>5} {best['delta_eff']:>+7.3f} "
          f"{ctrl['s']:>6} {ctrl_d:>+7.3f} {('LOSE' if ctrl_d>0 else 'not-lose'):>5}")

print("\nCost ledger for baseline vs best per scenario (effective factors):")
print(f"{'scenario':<24} {'plan':<22} {'s':>2} {'br':>4} {'H_W':>6} {'H_C':>4} {'e0':>12} {'K':>15} {'N_nom':>15} {'W_nom':>5} {'log2cost':>10} {'pt_cand':>7} {'cmp':>5}")
for nm in [s['name'] for s in scenarios]:
    res = results[nm]
    canon = res['canon']
    for tag, pl in [('base', res['base_plan']), ('best', res['best_plan'])]:
        m = pl['m_eff']
        lbl = tag + ':' + subset_label(canon, pl['keep'])
        print(f"{nm:<24} {lbl:<22} {pl['s']:>2} {m['branches']:>4} {m['H_W']:>6} {m['H_C']:>4} "
              f"{m['e0']:>12} {m['K']:>15} {m['N_nom']:>15} {m['W_nom']:>5} {m['log2_cost']:>10.3f} "
              f"{pl['cand_tests']:>7} {pl['prev_checks']:>5}")
    okp = [p for p in res['plans'] if p.get('ok')]
    tot_cand = sum(p['cand_tests'] for p in res['plans'])
    tot_padd = sum(p.get('point_adds', 0) for p in res['plans'])
    tot_cmp = sum(p.get('prev_checks', 0) for p in res['plans'])
    best_delta = res['best_plan']['delta_eff']
    saved = (2.0 ** (-best_delta)) if best_delta < 0 else 1.0
    print(f"  search cost: plans_evaluated={len(res['plans'])}, ok={len(okp)}, "
          f"integer-representation forms checked={sum(len(res['raw'])*p.get('s',0) for p in okp)}, "
          f"total candidate point tests={tot_cand}, total point additions={tot_padd}, "
          f"total previous-point comparisons={tot_cmp}, window={res['canon']['Ls']}x{res['canon']['Ss']}, "
          f"best proxy saving factor={saved:.4g}")

print("""
Hidden-factor accounting:
  * All plans leave the displayed Y powers (Y^10,Y^6,Y^8,Y^4,Y^2), interval
    exponent d/2, leading constant sqrt(12), and total form D_*(Y^10+Y^6 n^{d/2})
    unchanged.  Only D_* = 2^{O(sqrt n)} factors move: branches 2^s, outer K^4/
    NK/N^3, normalization bases s(s+1)/2, positivity slots s(s+1), and CRT
    register/W terms via W_nom.  Hence no O(n^(1/3)) or ECDLP improvement.
  * Point operations in column construction: baseline full plan candidate tests
    and point additions are listed above; deterministic shift budget is at most
    s(s+1)-2 candidate evaluations, <= s^2-1 exclusions per construction.  The
    subset search evaluates <=2^{s-mand} plans in these toys (bounded; max 64),
    all integer-form arithmetic, and in production is charged as O(s) single
    drops / O(s^2) pair drops rather than an unbounded exponential search.
  * Leading constant unchanged; possible hidden-factor wins are support-adaptive
    (zero/digit-sparse columns, boundary columns carrying only small constants)
    or small-order structured instances; generic large-order rank reduction
    loses via B^2 (or Y^2) height growth.  No circular use of discrete logs: the
    planner uses only integer lattice identities and point-coordinate equality
    for admissibility.  In small rank-2 fixtures Q lies in <P>, so every column
    point lies in the cyclic group and collisions/negations are abundant; that
    is a fixture artifact (known small order 9/107/517), not a generic law.
""")
print(f"Runtime: {time.perf_counter() - START:.3f} s")
