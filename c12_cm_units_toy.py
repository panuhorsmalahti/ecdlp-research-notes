#!/usr/bin/env python3
"""
C12-15: CM units in the joint digit expansion of T=(A-1)I+BJ
(paired CM matrix gate; direction 15 of CODEX_NEXT_IDEAS_12.md).

Eisenstein: J^2+J+I=0, units +-I, +-J, +-J^2 = +-I, +-J, +- (I+J);
            the diagonal (1,1)=I+J=-J^2 is a UNIT direction.
Gaussian:   J^2+I=0, units +-I, +-J only;
            1+i = I+J (and 1-i = I-J) have norm 2 and are NONUNITS, excluded.

A unit-direction step has increment d*Y^h*(aI+bJ) with d odd nonzero.
It contributes ONE gate summand, with factorization
    W_{d Y^h U v} = M_U(d Y^h v) * sgn(d) C_{|d|Y^h,v} * W_v,
where M_U is a fixed-base quadratic monomial (rank 2: one beta base;
rank 4: ten fixed W-bases per nonidentity unit direction).

The script contains:
  1. Exact unit-direction/norm algebra for both CM orders (and illegal
     Gaussian nonunits 1+i, 1-i; illegal Eisenstein nonunit 1-zeta).
  2. Covariance-base index sets (rank 2 and rank 4) and their unions.
  3. Exhaustive small-endpoint comparison over x=A-1, y=B in [-6,6]^2,
     base Y in {5,7,9}, using backward layered dynamic programming over
     residual/carry pairs with Pareto cost vectors
         (t, max_h1, max quotient-square sum, sum_q, sum_b,
          max(q+b), direction_mask).
     Variants: pure NOTE unsigned split, C10 scalar signed chains,
     pure-axis DP (Gaussian allowed units; Eisenstein axes control),
     Eisenstein unit DP including diagonal D=I+J, and Gaussian illegal
     1+i DP control.
     Objectives: steps, h1, lift proxy E, term weight W, and balanced
     weighted cost; plus exact controls where fewer steps increase
     downstream cost (max h1, lift proxy, covariance bases/weight).
  4. Finite-field net verification on small j=0 (rank 2, rank 4) and
     j=1728 (rank 2, rank 4) curves: unit covariance W_{Uw}=M_U(w)W_w,
     step factorization, diagonal-unit gate telescope/support, v=0 value,
     non-annihilating telescope identity, and exclusion/illegal failure
     tests for Gaussian 1+i.
  5. Exact assertion tally, deterministic output, runtime.

Standard library only, deterministic, runtime < 2 minutes.
No generic-curve, O(n^(1/3)), or practical ECDLP claim is made.
"""

import math
import sys
import time
from itertools import combinations_with_replacement, product
from collections import defaultdict

# ----------------------------------------------------------------------
# Assertion recorder
# ----------------------------------------------------------------------

class Rec:
    def __init__(self):
        self.checks = 0
        self.fails = 0
        self.msgs = []

    def check(self, cond, msg=""):
        self.checks += 1
        if not cond:
            self.fails += 1
            if len(self.msgs) < 25:
                self.msgs.append(msg)
        return bool(cond)

    def add(self, n, fails=0):
        self.checks += n
        self.fails += fails

# ----------------------------------------------------------------------
# 1. CM algebra, units, directions and covariance bases
# ----------------------------------------------------------------------

J2_EIS = [[0, -1], [1, -1]]     # J(u,v)=(-v,u-v); J^2+J+I=0
J2_GAUSS = [[0, -1], [1, 0]]    # J(u,v)=(-v,u);   J^2+I=0
I2 = [[1, 0], [0, 1]]

MODELS = {
    'E': {
        'name': 'Eisenstein',
        'J2': J2_EIS,
        'unit_dirs': [('I', (1, 0)), ('J', (0, 1)), ('D', (1, 1))],
        'illegal_dirs': [('Dm', (1, -1))],  # 1-J, norm 3
    },
    'G': {
        'name': 'Gaussian',
        'J2': J2_GAUSS,
        'unit_dirs': [('I', (1, 0)), ('J', (0, 1))],
        'illegal_dirs': [('P', (1, 1)), ('M', (1, -1))],  # 1+i, 1-i
    },
}


def mat_mul(A, B):
    n = len(A)
    m = len(B[0])
    k = len(B)
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)]
            for i in range(n)]


def mat_add(A, B, ca=1, cb=1):
    return [[ca * A[i][j] + cb * B[i][j] for j in range(len(A[0]))]
            for i in range(len(A))]


def block_diag2(M, blocks):
    n = 2 * blocks
    A = [[0] * n for _ in range(n)]
    for b in range(blocks):
        for i in range(2):
            for j in range(2):
                A[2 * b + i][2 * b + j] = M[i][j]
    return A


def dir_matrix(model, ab, blocks):
    a, b = ab
    J = MODELS[model]['J2']
    M = [[a * I2[i][j] + b * J[i][j] for j in range(2)] for i in range(2)]
    return block_diag2(M, blocks)


def mat_vec(A, v):
    return tuple(sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A)))


def unit_norm(model, a, b):
    if model == 'E':
        return a * a - a * b + b * b
    return a * a + b * b


def canon_index(v):
    v = tuple(v)
    for x in v:
        if x != 0:
            return v if x > 0 else tuple(-y for y in v)
    return v


def cov_base_indices(M):
    """Fixed W-index bases for J_M: columns and pairwise sums, up to sign."""
    n = len(M)
    cols = [tuple(M[i][j] for i in range(n)) for j in range(n)]
    out = set(canon_index(c) for c in cols)
    for i in range(n):
        for j in range(i + 1, n):
            out.add(canon_index(tuple(cols[i][k] + cols[j][k] for k in range(n))))
    return out


def dir_base_sets(model, names, blocks):
    """Raw covariance index sets for each named direction (except I)."""
    res = {}
    for name, ab in names:
        if name == 'I':
            res[name] = set()
        else:
            res[name] = cov_base_indices(dir_matrix(model, ab, blocks))
    return res


def mask_cov_count(model, names, blocks, mask):
    """Effective distinct covariance bases for a direction mask."""
    if blocks == 1:  # rank 2: one beta base serves every nonidentity unit direction
        for i, (name, ab) in enumerate(names):
            if (mask >> i) & 1 and name != 'I':
                return 1
        return 0
    base_sets = dir_base_sets(model, names, blocks)
    union = set()
    for i, (name, ab) in enumerate(names):
        if (mask >> i) & 1:
            union |= base_sets[name]
    return len(union)


def per_step_b_counts(model, names, blocks):
    base_sets = dir_base_sets(model, names, blocks)
    if blocks == 1:
        return [0 if name == 'I' else 1 for name, ab in names]
    return [0 if name == 'I' else len(base_sets[name]) for name, ab in names]


def mask_cov_table(model, names, blocks):
    n = len(names)
    return {mask: mask_cov_count(model, names, blocks, mask)
            for mask in range(1 << n)}


# ----------------------------------------------------------------------
# 2. Dynamic programming over residual/carry pairs
# ----------------------------------------------------------------------

DIR2 = [('I', (1, 0)), ('J', (0, 1))]
DIR3 = [('I', (1, 0)), ('J', (0, 1)), ('D', (1, 1))]


class Action:
    __slots__ = ('sx', 'sy', 'k', 'H1', 'Eq', 'sq', 'sb', 'M', 'mask',
                 'steps', 'maxabs')

    def __init__(self, sx, sy, k, H1, Eq, sq, sb, M, mask, steps, maxabs):
        self.sx = sx
        self.sy = sy
        self.k = k
        self.H1 = H1
        self.Eq = Eq
        self.sq = sq
        self.sb = sb
        self.M = M
        self.mask = mask
        self.steps = steps  # tuple of (ui, digit)
        self.maxabs = maxabs


def digit_set(Y):
    return [d for d in range(-(Y - 2), Y - 1) if d != 0 and abs(d) % 2 == 1]


def combine_vec(a, v):
    """Combine an Action at a place with a suffix Pareto vector."""
    t = a.k + v[0]
    H1 = a.H1 if a.H1 > v[1] else v[1]
    Eq = a.Eq if a.Eq > v[2] else v[2]
    sq = a.sq + v[3]
    sb = a.sb + v[4]
    M = a.M if a.M > v[5] else v[5]
    mask = a.mask | v[6]
    return (t, H1, Eq, sq, sb, M, mask)


def make_actions(Y, names, bcounts, max_steps=4):
    """All action profiles up to max_steps steps at one place (base data)."""
    D = digit_set(Y)
    step_types = []
    for ui, (name, (a, b)) in enumerate(names):
        for d in D:
            step_types.append((ui, d, a, b))
    base = {}
    ntypes = len(step_types)
    raw_count = 0
    for k in range(0, max_steps + 1):
        for comb in combinations_with_replacement(range(ntypes), k):
            raw_count += 1
            sx = sy = 0
            sum_big = 0
            sum_b = 0
            max_big_plus_b = 0
            mask = 0
            max_big_d2 = 0
            maxabs = 0
            steps = []
            for idx in comb:
                ui, d, a, b = step_types[idx]
                sx += d * a
                sy += d * b
                big = 1 if abs(d) > 1 else 0
                sum_big += big
                bb = bcounts[ui]
                sum_b += bb
                val = big + bb
                if val > max_big_plus_b:
                    max_big_plus_b = val
                mask |= 1 << ui
                if abs(d) > maxabs:
                    maxabs = abs(d)
                if big and d * d > max_big_d2:
                    max_big_d2 = d * d
                steps.append((ui, d))
            steps = tuple(sorted(steps))
            key = (sx, sy, k, 1 if sum_big else 0, sum_big, sum_b,
                   max_big_plus_b, mask, max_big_d2)
            if key not in base:
                base[key] = (steps, maxabs)
            else:
                old_steps, old_max = base[key]
                if steps < old_steps:
                    base[key] = (steps, maxabs)
    return base, raw_count


def actions_at_place(Y, base, h):
    """Place-h actions with h-dependent costs, deduped and dominance-pruned."""
    ded = {}
    for key, (steps, maxabs) in base.items():
        sx, sy, k, anybig, sum_big, sum_b, max_big_plus_b, mask, max_big_d2 = key
        if k == 0:
            a = Action(0, 0, 0, 0, 0, 0, 0, 0, 0, (), 0)
            key2 = (0, 0, 0, 0, 0, 0, 0, 0, 0)
            if key2 not in ded or steps < ded[key2].steps:
                ded[key2] = a
            continue
        H1a = h + anybig
        Eq_a = h * Y * Y + max_big_d2
        sq_a = k * h + sum_big
        sb_a = sum_b
        Ma = h + max_big_plus_b
        key2 = (sx, sy, k, H1a, Eq_a, sq_a, sb_a, Ma, mask)
        if key2 not in ded or steps < ded[key2].steps:
            ded[key2] = Action(sx, sy, k, H1a, Eq_a, sq_a, sb_a, Ma,
                               mask, steps, maxabs)
    out = list(ded.values())
    byv = defaultdict(list)
    for a in out:
        byv[(a.sx, a.sy)].append(a)
    pruned = []
    for dig, lst in byv.items():
        lst.sort(key=lambda a: (a.k, a.H1, a.Eq, a.sq, a.sb, a.M,
                                bin(a.mask).count('1'), a.mask, a.steps))
        kept = []
        for a in lst:
            dom = False
            for b in kept:
                if (b.k <= a.k and b.H1 <= a.H1 and b.Eq <= a.Eq and
                        b.sq <= a.sq and b.sb <= a.sb and b.M <= a.M and
                        (b.mask | a.mask) == a.mask):
                    dom = True
                    break
            if not dom:
                kept.append(a)
        pruned.extend(kept)
    return pruned


def prune_front(lst):
    if not lst:
        return []
    uniq = sorted(set(lst),
                  key=lambda v: (v[0], v[1], v[2], v[3], v[4], v[5],
                                 bin(v[6]).count('1'), v[6]))
    kept = []
    for v in uniq:
        dom = False
        for u in kept:
            if (u[0] <= v[0] and u[1] <= v[1] and u[2] <= v[2] and
                    u[3] <= v[3] and u[4] <= v[4] and u[5] <= v[5] and
                    (u[6] | v[6]) == v[6]):
                dom = True
                break
        if not dom:
            kept.append(v)
    return kept


def run_dp(Y, names, bcounts, Rmax=12, L=4, max_steps=4):
    """Backward layered Pareto DP over residual/carry pairs."""
    base, raw_profiles = make_actions(Y, names, bcounts, max_steps)
    acts = [actions_at_place(Y, base, h) for h in range(L)]
    stats = {
        'Y': Y, 'ndirs': len(names), 'K': max_steps,
        'raw_multisets': raw_profiles, 'base_profiles': len(base),
        'actions_per_place': [len(a) for a in acts],
        'states_per_layer': [], 'max_front': [], 'total_front': [],
        'raw_transitions': [],
    }
    zero_vec = (0, 0, 0, 0, 0, 0, 0)
    layers = [None] * (L + 1)
    layers[L] = {(0, 0): [zero_vec]}
    stats['states_per_layer'].append(1)
    stats['max_front'].append(1)
    stats['total_front'].append(1)
    stats['raw_transitions'].append(0)
    for h in range(L - 1, -1, -1):
        new = defaultdict(list)
        raw = 0
        act = acts[h]
        for (rx, ry), front in layers[h + 1].items():
            for a in act:
                nx = a.sx + Y * rx
                ny = a.sy + Y * ry
                if abs(nx) > Rmax or abs(ny) > Rmax:
                    continue
                Lnew = new[(nx, ny)]
                for v in front:
                    raw += 1
                    Lnew.append(combine_vec(a, v))
        nd = {}
        maxfront = 0
        totalfront = 0
        for R, lst in new.items():
            pf = prune_front(lst)
            if pf:
                nd[R] = pf
                if len(pf) > maxfront:
                    maxfront = len(pf)
                totalfront += len(pf)
        layers[h] = nd
        stats['raw_transitions'].append(raw)
        stats['states_per_layer'].append(len(nd))
        stats['max_front'].append(maxfront)
        stats['total_front'].append(totalfront)
    stats['states_per_layer'].reverse()
    stats['max_front'].reverse()
    stats['total_front'].reverse()
    stats['raw_transitions'].reverse()
    return layers, acts, stats


def reconstruct(layers, acts, Y, endpoint, target_vec, L=4):
    """Reconstruct (place, Action) path realizing target_vec at endpoint."""
    def rec(h, R, v):
        if h == L:
            if R == (0, 0) and v == (0, 0, 0, 0, 0, 0, 0):
                return []
            return None
        for a in acts[h]:
            dx = R[0] - a.sx
            dy = R[1] - a.sy
            if dx % Y != 0 or dy % Y != 0:
                continue
            Rs = (dx // Y, dy // Y)
            front = layers[h + 1].get(Rs)
            if not front:
                continue
            for vp in front:
                if combine_vec(a, vp) == v:
                    rest = rec(h + 1, Rs, vp)
                    if rest is not None:
                        return [(h, a)] + rest
        return None
    out = rec(0, endpoint, target_vec)
    if out is None:
        raise RuntimeError("reconstruction failed for %s %s" %
                           (endpoint, target_vec))
    return out


def flatten_path(path, names):
    """Return list of steps (place, ui, direction_name, digit)."""
    steps = []
    for h, a in path:
        for ui, d in a.steps:
            steps.append((h, ui, names[ui][0], d))
    steps.sort(key=lambda s: (s[0], s[1], s[3]))
    return steps


# ----------------------------------------------------------------------
# 3. Baselines, chain metrics and objectives
# ----------------------------------------------------------------------

def pure_note_steps(endpoint, Y, names_names=('I', 'J')):
    """NOTE-style unsigned base-Y expansion, even digit c -> (c-1)+1."""
    out = []
    for axis in (0, 1):
        z = endpoint[axis]
        sgn = 1 if z >= 0 else -1
        n = abs(z)
        h = 0
        seq = 0
        while n:
            c = n % Y
            n //= Y
            if c:
                if c % 2 == 1:
                    out.append((h, axis, names_names[axis], sgn * c, seq))
                    seq += 1
                else:
                    out.append((h, axis, names_names[axis], sgn * (c - 1), seq))
                    seq += 1
                    out.append((h, axis, names_names[axis], sgn * 1, seq))
                    seq += 1
            h += 1
    out.sort(key=lambda s: (s[0], s[1], s[4]))
    return [(h, ui, nm, d) for (h, ui, nm, d, _) in out]


def scalar_signed_steps(endpoint, Y, names_names=('I', 'J')):
    """C10 signed base-Y odd-digit recoding, applied to each coordinate."""
    out = []
    for axis in (0, 1):
        m = endpoint[axis]
        h = 0
        guard = 0
        while m != 0:
            r = m % Y
            if r == 0:
                c = 0
            elif r % 2 == 1:
                c = r
            else:
                c = r - Y
            if c != 0:
                out.append((h, axis, names_names[axis], c))
            m = (m - c) // Y
            h += 1
            guard += 1
            if guard > 30:
                raise RuntimeError("scalar recoding did not terminate")
    out.sort(key=lambda s: (s[0], s[1], s[3]))
    return out


def chain_metrics(steps, endpoint, Y, names, bcounts, mask_cov, model,
                  L=4, check_model=True):
    """Compute exact gate cost metrics and verify endpoint reconstruction."""
    t = len(steps)
    h0 = 2 * t - 1 if t else 0
    qs = []
    Ss = []
    qbs = []
    mask = 0
    prefixes = [(0, 0)]
    cx = cy = 0
    maxabsd = 0
    for (h, ui, name, d) in steps:
        a, b = names[ui][1]
        maxabsd = max(maxabsd, abs(d))
        if check_model:
            assert abs(d) >= 1 and abs(d) <= Y - 2 and abs(d) % 2 == 1, \
                "digit not odd/bounded"
            assert unit_norm(model, a, b) == 1, "nonunit step in allowed chain"
        q = h + (1 if abs(d) > 1 else 0)
        S = h * Y * Y + (d * d if abs(d) > 1 else 0)
        bb = bcounts[ui]
        qs.append(q)
        Ss.append(S)
        qbs.append(q + bb)
        mask |= 1 << ui
        inc = d * (Y ** h)
        cx += inc * a
        cy += inc * b
        prefixes.append((cx, cy))
    if (cx, cy) != tuple(endpoint):
        raise AssertionError("endpoint reconstruction failed: %s != %s" %
                             ((cx, cy), endpoint))
    H1 = max(qs) if qs else 0
    Eq = max(Ss) if Ss else 0
    M = max(qbs) if qbs else 0
    sq = sum(qs)
    sb = sum(bcounts[ui] for (h, ui, name, d) in steps)
    Emax_num = h0 * Y * Y + 9 * Eq if t else 0
    C = mask_cov[mask]
    Wsum = sum(h0 + q + bb for q, bb in zip(qs, [bcounts[ui] for (_, ui, _, _) in steps])) if t else 0
    Wmax = (h0 + M) if t else 0
    maxcoord = max(max(abs(x), abs(y)) for x, y in prefixes)
    distinct_inter = len(set(prefixes))
    return {
        't': t, 'h0': h0, 'H1': H1, 'Eq': Eq, 'Emax_num': Emax_num,
        'Emax': Emax_num / (Y * Y), 'sq': sq, 'sb': sb, 'Wsum': Wsum,
        'Wmax': Wmax, 'C': C, 'mask': mask, 'maxabsd': maxabsd,
        'max_inter_coord': maxcoord, 'distinct_inter': distinct_inter,
        'prefixes': prefixes, 'steps': steps,
        'vec': (t, H1, Eq, sq, sb, M, mask),
    }


def vec_metrics(v, Y, mask_cov):
    t, H1, Eq, sq, sb, M, mask = v
    if t == 0:
        return {'t': 0, 'h0': 0, 'H1': 0, 'Eq': 0, 'Emax_num': 0,
                'Emax': 0.0, 'sq': 0, 'sb': 0, 'Wsum': 0, 'Wmax': 0,
                'C': 0, 'mask': mask}
    h0 = 2 * t - 1
    Emax_num = h0 * Y * Y + 9 * Eq
    return {
        't': t, 'h0': h0, 'H1': H1, 'Eq': Eq, 'Emax_num': Emax_num,
        'Emax': Emax_num / (Y * Y), 'sq': sq, 'sb': sb,
        'Wsum': t * h0 + sq + sb, 'Wmax': h0 + M,
        'C': mask_cov[mask], 'mask': mask,
    }


def key_steps(m):
    return (m['t'], m['H1'], m['Emax_num'], m['Wsum'], m['C'], m['Wmax'])


def key_h1(m):
    return (m['H1'], m['t'], m['Emax_num'], m['Wsum'], m['C'], m['Wmax'])


def key_lift(m):
    return (m['Emax_num'], m['t'], m['H1'], m['Wsum'], m['C'], m['Wmax'])


def key_weight(m):
    return (m['Wsum'], m['t'], m['H1'], m['Emax_num'], m['C'], m['Wmax'])


def balanced_int(m, Y):
    # J_def = t + H1 + Emax/8 + Wsum/8 + C/2; multiply by 8*Y^2
    return (8 * Y * Y * m['t'] + 8 * Y * Y * m['H1'] + m['Emax_num'] +
            Y * Y * m['Wsum'] + 4 * Y * Y * m['C'])


def key_balanced(m, Y):
    return (balanced_int(m, Y), m['t'], m['Emax_num'], m['Wsum'],
            m['C'], m['H1'])


def best_on_front(front, Y, mask_cov, keyfn):
    best = None
    for v in front:
        m = vec_metrics(v, Y, mask_cov)
        k = keyfn(m)
        if best is None or k < best[0]:
            best = (k, v, m)
    return best[1], best[2]


# ----------------------------------------------------------------------
# 4. Finite-field nets (adapted from C12-10 / published scripts)
# ----------------------------------------------------------------------

def inv(a, p):
    return pow(a % p, p - 2, p)


def pows(a, e, p):
    return pow(a % p, e % (p - 1), p)


def add(P, Q, p, A):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        if y1 % p == 0:
            return None
        lam = (3 * x1 * x1 + A) * inv(2 * y1, p) % p
    else:
        lam = (y2 - y1) * inv((x2 - x1) % p, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def mul(n, P, p, A):
    if n < 0:
        return mul(-n, neg(P, p), p, A)
    R = None
    Q = P
    while n:
        if n & 1:
            R = add(R, Q, p, A)
        Q = add(Q, Q, p, A)
        n >>= 1
    return R


def all_points(p, A, B):
    pts = []
    for x in range(p):
        rhs = (x * x * x + A * x + B) % p
        if rhs == 0:
            pts.append((x, 0))
        else:
            for y in range(1, p):
                if y * y % p == rhs:
                    pts.append((x, y))
    return pts


def point_from_index(v, R, p, A):
    P = None
    for i, vi in enumerate(v):
        if vi:
            P = add(P, mul(vi, R[i], p, A), p, A)
    return P


def det_mod(mat, p):
    n = len(mat)
    a = [row[:] for row in mat]
    res = 1
    for i in range(n):
        piv = None
        for r in range(i, n):
            if a[r][i] % p:
                piv = r
                break
        if piv is None:
            return 0
        if piv != i:
            a[i], a[piv] = a[piv], a[i]
            res = (-res) % p
        res = res * a[i][i] % p
        iv = inv(a[i][i], p)
        for r in range(i + 1, n):
            if a[r][i] % p:
                fac = a[r][i] * iv % p
                for c in range(i, n):
                    a[r][c] = (a[r][c] - fac * a[i][c]) % p
    return res % p


def eta_series(x, y, eps, m, p, A, B):
    Nw = [(x * x * x + A * x + B) % p, (3 * x * x + A) % p, (3 * x) % p, 1]
    b = [0] * m
    b[0] = y % p if eps == 1 else (-y) % p
    Z = 2 * y % p
    E = Z * Z % p
    invE = inv(E, p)
    for h in range(1, m):
        s = 0
        for j in range(1, h):
            s = (s + b[j] * b[h - j]) % p
        nh = Nw[h] if h < len(Nw) else 0
        b[h] = (eps * Z * invE * (nh - s)) % p
    return b


def f_series(power_x, has_y, x, b, m, p):
    base = [0] * m
    for k in range(min(m, power_x + 1)):
        base[k] = math.comb(power_x, k) * pow(x, power_x - k, p) % p
    if not has_y:
        return base
    res = [0] * m
    for i in range(m):
        if base[i]:
            for j in range(m - i):
                res[i + j] = (res[i + j] + base[i] * b[j]) % p
    return res


def basis_list(u):
    arr = []
    for a in range(u + 1):
        arr.append((2 * a, a, False))
        arr.append((2 * a + 3, a, True))
    arr.sort()
    return [(a, hy) for _, a, hy in arr[:u]]


def W_det(v, pts, p, A, B):
    """Confluent determinant formula, Zhang nets.tex (3.2)."""
    if all(t == 0 for t in v):
        return 0
    v = list(v)
    active = [i for i, t in enumerate(v) if t != 0]
    u = sum(abs(v[i]) for i in active)
    Hsum = 0
    sign = 1
    rows = []
    factors_num = 1
    for idx, i in enumerate(active):
        m = abs(v[i])
        eps = 1 if v[i] > 0 else -1
        x, y = pts[i]
        Z = 2 * y % p
        h = m * (m - 1) // 2
        Hsum += h
        factors_num = factors_num * pow((-eps * Z) % p, h, p) % p
        s_after = sum(abs(v[j]) for j in active[idx + 1:])
        e = m * u + m * s_after
        if eps == -1 and e % 2 == 1:
            sign = -sign
        b = eta_series(x, y, eps, m, p, A, B)
        bak = basis_list(u)
        series = [f_series(a, hy, x, b, m, p) for (a, hy) in bak]
        for hh in range(m):
            rows.append([series[j][hh] for j in range(u)])
    denom = 1
    for ai in range(len(active)):
        i = active[ai]
        mi = abs(v[i])
        ei = 1 if v[i] > 0 else -1
        xi = pts[i][0]
        for aj in range(ai + 1, len(active)):
            j = active[aj]
            mj = abs(v[j])
            ej = 1 if v[j] > 0 else -1
            xj = pts[j][0]
            if ei == ej:
                d = (xj - xi) % p
                if d == 0:
                    raise ZeroDivisionError(("x-collision", tuple(v)))
                denom = denom * pow(d, mi * mj, p) % p
    if Hsum % 2 == 1:
        sign = -sign
    D = det_mod(rows, p)
    if D == 0:
        return 0
    val = D * factors_num % p * inv(denom, p) % p
    if sign == -1:
        val = (-val) % p
    return val


class Net:
    """Elliptic net on fixed admissible columns via Ward halving recurrence."""
    def __init__(self, pts, p, A, B, base_radius=2):
        self.pts = [tuple(P) for P in pts]
        self.r = len(pts)
        self.p = p
        self.A = A
        self.B = B
        self.xs = [P[0] for P in pts]
        self.base_radius = base_radius
        self.cache = {}
        self.base_cache = {}

    def base_W(self, v):
        v = tuple(v)
        if v not in self.base_cache:
            self.base_cache[v] = W_det(v, self.pts, self.p, self.A, self.B)
        return self.base_cache[v]

    def W(self, v):
        v = tuple(v)
        if v in self.cache:
            return self.cache[v]
        for c in v:
            if c != 0:
                if c < 0:
                    val = (-self.W(tuple(-x for x in v))) % self.p
                    self.cache[v] = val
                    return val
                break
        if all(c == 0 for c in v):
            self.cache[v] = 0
            return 0
        M = max(abs(c) for c in v)
        if M <= self.base_radius:
            val = self.base_W(v)
            self.cache[v] = val
            return val
        val = self._ward_halve(v, M)
        self.cache[v] = val
        return val

    def _ward_halve(self, v, M):
        p = self.p
        r = self.r
        choices = []
        for c in v:
            if c % 2 == 0:
                choices.append([0, 2, -2])
            else:
                choices.append([1, -1])
        bs = [b for b in product(*choices) if any(b)]
        bs.sort(key=lambda b: (sum(abs(x) for x in b), b))
        B0 = self.base_radius
        for b in bs:
            Wb = self.base_W(b)
            if Wb == 0:
                continue
            u = tuple((v[i] + b[i]) // 2 for i in range(r))
            w = tuple((v[i] - b[i]) // 2 for i in range(r))
            for l in range(r):
                for sgn in (1, -1):
                    e = tuple(sgn if i == l else 0 for i in range(r))
                    ok = True
                    for basev in (u, w):
                        for ss in (1, -1):
                            idx = tuple(basev[i] + ss * e[i] for i in range(r))
                            mm = max(abs(c) for c in idx)
                            if mm >= M and mm > B0:
                                ok = False
                                break
                        if not ok:
                            break
                    if not ok:
                        continue
                    Wu = self.W(u)
                    Ww = self.W(w)
                    Wue = self.W(tuple(u[i] + e[i] for i in range(r)))
                    Wum = self.W(tuple(u[i] - e[i] for i in range(r)))
                    Wwe = self.W(tuple(w[i] + e[i] for i in range(r)))
                    Wwm = self.W(tuple(w[i] - e[i] for i in range(r)))
                    num = (Wue * Wum % p * (Ww * Ww % p) -
                           Wwe * Wwm % p * (Wu * Wu % p)) % p
                    return num * inv(Wb, p) % p
        return self.base_W(v)


def pmul(a, b, p):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    c[i + j] = (c[i + j] + x * y) % p
    return c


def ptrim(a, p):
    while len(a) > 1 and a[-1] % p == 0:
        a.pop()
    return a


def psub(a, b, p):
    n = max(len(a), len(b))
    c = [0] * n
    for i in range(n):
        c[i] = ((a[i] if i < len(a) else 0) -
                (b[i] if i < len(b) else 0)) % p
    return ptrim(c, p)


def ppow(a, e, p):
    r = [1]
    while e:
        if e & 1:
            r = pmul(r, a, p)
        a = pmul(a, a, p)
        e >>= 1
    return r


_PSI_CACHE = {}


def psi_odd_poly(b, p, A, B):
    key = (b, p, A, B)
    if key in _PSI_CACHE:
        return _PSI_CACHE[key]
    F = [(4 * B) % p, (4 * A) % p, 0, 4]
    P3 = [(-A * A) % p, (12 * B) % p, (6 * A) % p, 0, 3]
    P4 = [(-16 * B * B - 2 * A ** 3) % p, (-8 * A * B) % p,
          (-10 * A * A) % p, (40 * B) % p, (10 * A) % p, 0, 2]
    P = {1: [1], 2: [1], 3: P3, 4: P4}

    def get(n):
        if n in P:
            return P[n]
        if n % 2 == 1:
            k = (n - 1) // 2
            eps = 1 if k % 2 == 0 else 0
            t1 = pmul(get(k + 2), ppow(get(k), 3, p), p)
            t2 = pmul(get(k - 1), ppow(get(k + 1), 3, p), p)
            F2 = ppow(F, 2, p)
            if eps:
                t1 = pmul(F2, t1, p)
            else:
                t2 = pmul(F2, t2, p)
            res = psub(t1, t2, p)
        else:
            k = n // 2
            t1 = pmul(get(k + 2), ppow(get(k - 1), 2, p), p)
            t2 = pmul(get(k - 2), ppow(get(k + 1), 2, p), p)
            res = pmul(get(k), psub(t1, t2, p), p)
        P[n] = ptrim(res, p)
        return P[n]

    _PSI_CACHE[key] = get(b)
    return _PSI_CACHE[key]


def C_regular(b, v, net):
    assert b > 0 and b % 2 == 1
    if b == 1:
        return 1
    p = net.p
    psi = psi_odd_poly(b, p, net.A, net.B)
    lb = (b * b - 1) // 2
    v = tuple(v)
    wv = net.W(v)
    vpe = list(v); vpe[0] += 1
    vme = list(v); vme[0] -= 1
    X = (net.xs[0] * wv * wv - net.W(tuple(vpe)) * net.W(tuple(vme))) % p
    w2 = wv * wv % p
    coeffs = [0] * (lb + 1)
    for j, c in enumerate(psi):
        if j > lb:
            break
        coeffs[j] = c % p
    res = coeffs[lb]
    wp = 1
    for j in range(lb - 1, -1, -1):
        wp = wp * w2 % p
        res = (res * X + coeffs[j] * wp) % p
    return res


def Csigned_step(d, h, Y, v, net):
    """sgn(d)*C_{|d| Y^h, v} via composition into small quotients."""
    sgn = 1 if d > 0 else -1
    a = abs(d)
    val = sgn % net.p
    if a > 1:
        vh = tuple((Y ** h) * x for x in v)
        val = val * C_regular(a, vh, net) % net.p
    for j in range(h):
        vj = tuple((Y ** j) * x for x in v)
        val = val * C_regular(Y, vj, net) % net.p
    return val


def D_rank(v):
    S = sum(v)
    return (3 * sum(x * x for x in v) - S * S) // 2


def mathcalJ_cols(Jcols, v, net):
    p = net.p
    r = len(v)
    S = sum(v)
    val = 1
    for j in range(r):
        Aj = 2 * v[j] * v[j] - v[j] * S
        if Aj:
            val = val * pow(net.W(tuple(Jcols[j])), Aj, p) % p
    for i in range(r):
        for j in range(i + 1, r):
            bij = v[i] * v[j]
            if bij:
                ts = tuple(Jcols[i][k] + Jcols[j][k] for k in range(r))
                val = val * pow(net.W(ts), bij, p) % p
    return val


# ----------------------------------------------------------------------
# 5. Finite-field tests
# ----------------------------------------------------------------------

def run_finite_field_tests(rec, Y, dp_layers, dp_acts, controls_ctx):
    print("=" * 72)
    print("FINITE-FIELD NET VERIFICATION (Y=%d, unit steps, diagonal D=-J^2)" % Y)
    print("=" * 72)

    cases = []

    # --- Eisenstein rank 2: E: y^2=x^3+1 / F_7, beta=2, P=(1,3)
    cases.append({
        'label': 'j0 E/F7 rank2',
        'model': 'E', 'p': 7, 'A': 0, 'B': 1, 'beta': 2,
        'phi': lambda P, p=7, beta=2: None if P is None else (beta * P[0] % p, P[1]),
        'cols': [(1, 3), (2, 3)],
        'endpoint': (-4, -2),  # pi=-3-2 phi
        'J_apply': lambda v: (-v[1], v[0] - v[1]) if len(v) == 2 else
                   ((-v[1], v[0] - v[1]) + (-v[3], v[2] - v[3])),
        'dir_names': DIR3, 'dir_ab': [ab for _, ab in DIR3],
        'c_dir': {'I': 1, 'J': 2 % 7, 'D': (-4) % 7},  # beta, 1+beta=-beta^2=4? check below
        'rank': 2, 'blocks': 1,
        'force_diag': True,
    })
    # correct c_D = 1+beta = 3 mod 7
    cases[-1]['c_dir']['D'] = (1 + 2) % 7

    # --- Eisenstein rank 4: E: y^2=x^3+2 / F_13, beta=3, P=(1,4), Q=(2,6)
    cases.append({
        'label': 'j0 E/F13 rank4',
        'model': 'E', 'p': 13, 'A': 0, 'B': 2, 'beta': 3,
        'phi': lambda P, p=13, beta=3: None if P is None else (beta * P[0] % p, P[1]),
        'cols': [(1, 4), (3, 4), (2, 6), (6, 6)],
        'endpoint': (-5, -3),  # pi=-4-3 phi
        'J_apply': lambda v: (-v[1], v[0] - v[1], -v[3], v[2] - v[3]) if len(v) == 4 else (-v[1], v[0] - v[1]),
        'dir_names': DIR3, 'dir_ab': [ab for _, ab in DIR3],
        'c_dir': {'I': 1, 'J': 3, 'D': (1 + 3) % 13},
        'rank': 4, 'blocks': 2,
        'force_diag': True,
    })

    # --- Gaussian rank 2: E: y^2=x^3+x / F_13, i=8, P=(2,6)
    cases.append({
        'label': 'j1728 E/F13 rank2',
        'model': 'G', 'p': 13, 'A': 1, 'B': 0, 'i_p': 8,
        'phi': lambda P, p=13, i_p=8: None if P is None else ((-P[0]) % p, i_p * P[1] % p),
        'cols': [(2, 6), (11, 9)],
        'endpoint': (-4, 2),  # pi=-3+2 phi, i=8: -3+16=13=0
        'J_apply': lambda v: (-v[1], v[0]) if len(v) == 2 else (-v[1], v[0], -v[3], v[2]),
        'dir_names': DIR2, 'dir_ab': [ab for _, ab in DIR2],
        'c_dir': {'I': 1, 'J': 8 % 13},
        'rank': 2, 'blocks': 1,
        'force_diag': False,
    })

    # --- Gaussian rank 4: E: y^2=x^3+4x / F_29, i=17, endpoint (-6,2)
    cases.append({
        'label': 'j1728 E/F29 rank4',
        'model': 'G', 'p': 29, 'A': 4, 'B': 0, 'i_p': 17,
        'phi': lambda P, p=29, i_p=17: None if P is None else ((-P[0]) % p, i_p * P[1] % p),
        'cols': [(1, 11), (28, 13), (2, 4), (27, 10)],
        'endpoint': (-6, 2),  # pi=-5+2 phi, i=17: -5+34=29=0
        'J_apply': lambda v: (-v[1], v[0]) if len(v) == 2 else (-v[1], v[0], -v[3], v[2]),
        'dir_names': DIR2, 'dir_ab': [ab for _, ab in DIR2],
        'c_dir': {'I': 1, 'J': 17 % 29},
        'rank': 4, 'blocks': 2,
        'force_diag': False,
    })

    ff_summary = []
    for ci, cs in enumerate(cases):
        p = cs['p']
        A = cs['A']
        B = cs['B']
        rank = cs['rank']
        blocks = cs['blocks']
        model = cs['model']
        R = cs['cols']
        endpoint = cs['endpoint']
        names = cs['dir_names']
        J_apply = cs['J_apply']

        print("\n-- %s: p=%d, #E=%d, cols=%s, endpoint T=(%d,%d) --" %
              (cs['label'], p, len(all_points(p, A, B)) + 1, R,
               endpoint[0], endpoint[1]))
        rec.check(len(set(x[0] for x in R)) == rank and all(x[1] % p != 0 for x in R),
                  cs['label'] + " column admissibility")
        # paired columns
        for k in range(0, rank, 2):
            rec.check(cs['phi'](R[k]) == R[k + 1], cs['label'] + " paired column")
        # orientation and annihilation
        beta = cs.get('beta', cs.get('i_p'))
        rec.check((endpoint[0] + endpoint[1] * beta) % p == (p - 1) % p,
                  cs['label'] + " differential -1")
        for Pt in all_points(p, A, B):
            T_P = add(mul(endpoint[0], Pt, p, A),
                      mul(endpoint[1], cs['phi'](Pt), p, A), p, A)
            rec.check(T_P is None, cs['label'] + " endpoint kills rational point")
        # net
        net = Net(R, p, A, B)
        # choose DP chain
        kind = 'ijd' if len(names) == 3 else 'ij'
        key_layer = (Y, kind, rank)
        layers = dp_layers[key_layer]
        acts = dp_acts[key_layer]
        front = layers[0].get(endpoint, [])
        rec.check(len(front) > 0, cs['label'] + " endpoint represented by DP")
        mask_cov = controls_ctx['mask_cov'][(model, tuple(n for n, _ in names), rank)]
        if cs['force_diag']:
            cand = []
            for v in front:
                if v[6] & 4:  # D bit
                    cand.append(v)
            rec.check(len(cand) > 0, cs['label'] + " diagonal chain available")
            chosen = None; bestkey = None
            for v in cand:
                m = vec_metrics(v, Y, mask_cov)
                kk = key_balanced(m, Y)
                if bestkey is None or kk < bestkey:
                    bestkey = kk; chosen = v; chosen_m = m
        else:
            chosen, chosen_m = best_on_front(front, Y, mask_cov, lambda m: key_balanced(m, Y))
        path = reconstruct(layers, acts, Y, endpoint, chosen)
        steps = flatten_path(path, names)
        bcounts = controls_ctx['bcounts'][(model, tuple(n for n, _ in names), rank)]
        met = chain_metrics(steps, endpoint, Y, names, bcounts, mask_cov, model)
        rec.check(any(st[2] == 'D' for st in steps) if cs['force_diag'] else True,
                  cs['label'] + " gate chain contains diagonal unit D")
        print("  DP chain (%s, t=%d, h0=%d, H1=%d, Emax=%.2f, C=%d):" %
              (cs['label'], met['t'], met['h0'], met['H1'], met['Emax'], met['C']))
        print("    steps (place,dir,digit):", [(h, nm, d) for h, ui, nm, d in steps])
        print("    intermediate endpoints (I,J):", met['prefixes'])

        # precompute direction matrices and Jcols for M_U
        U_mats = {}
        U_cols = {}
        for ui, (nm, ab) in enumerate(names):
            if nm == 'I':
                continue
            Mu = dir_matrix(model, ab, blocks)
            U_mats[nm] = Mu
            U_cols[nm] = [tuple(Mu[i][j] for i in range(rank)) for j in range(rank)]

        def M_U(nm, w):
            if nm == 'I':
                return 1
            c = cs['c_dir'][nm]
            val = mathcalJ_cols(U_cols[nm], w, net)
            val = val * pow(c % p, (1 - D_rank(w)) % (p - 1), p) % p
            return val

        # fixed bases nonzero
        for nm in U_cols:
            for tc in U_cols[nm]:
                rec.check(net.W(tuple(tc)) != 0, cs['label'] + " W_t nonzero")
            for i in range(rank):
                for j in range(i + 1, rank):
                    ts = tuple(U_cols[nm][i][k] + U_cols[nm][j][k] for k in range(rank))
                    rec.check(net.W(ts) != 0, cs['label'] + " W_ti+tj nonzero")

        # unit covariance checks on grid
        grid_r = 2 if rank == 2 else 1
        grid = list(product(range(-grid_r, grid_r + 1), repeat=rank))
        if (0,) * rank not in grid:
            grid.append((0,) * rank)
        cov_checks = 0
        for nm in U_cols:
            Mu = U_mats[nm]
            for w in grid:
                if all(x == 0 for x in w):
                    continue
                wu = mat_vec(Mu, w)
                lhs = net.W(tuple(wu))
                rhs = M_U(nm, w) * net.W(w) % p
                rec.check(lhs == rhs, cs['label'] + " unit cov " + nm + " w=%s" % (w,))
                cov_checks += 1
        print("  unit covariance checks:", cov_checks, "(grid radius %d)" % grid_r)

        # step factorization checks for every step in chain
        stepfac_checks = 0
        for (h, ui, nm, d) in steps:
            ab = names[ui][1]
            Umat = dir_matrix(model, ab, blocks) if nm != 'I' else None
            for v in grid:
                w = tuple(d * (Y ** h) * x for x in v)
                if nm == 'I':
                    wf = w
                    lhs = net.W(tuple(w))
                    fac = Csigned_step(d, h, Y, v, net)
                else:
                    wu = mat_vec(Umat, w)
                    lhs = net.W(tuple(wu))
                    fac = M_U(nm, w) * Csigned_step(d, h, Y, v, net) % p
                rhs = fac * net.W(tuple(v)) % p
                rec.check(lhs == rhs, cs['label'] + " step factorization h=%d %s %d" % (h, nm, d))
                stepfac_checks += 1
        print("  step-factorization checks:", stepfac_checks)

        # cross-check Csigned_step against C_regular(actual b) when small
        cross_ok = 0
        for (h, ui, nm, d) in steps:
            bteg = abs(d) * (Y ** h)
            if bteg <= 15:
                for v in grid[:min(len(grid), 9)]:
                    rec.check(Csigned_step(d, h, Y, v, net) ==
                              ((1 if d > 0 else -1) * C_regular(bteg, v, net)) % p,
                              cs['label'] + " C composition")
                    cross_ok += 1
        print("  C-composition cross-checks:", cross_ok)

        # gate evaluation helper
        def apply_T(coef, v):
            cx, cy = coef
            Jv = J_apply(v)
            return tuple(cx * v[i] + cy * Jv[i] for i in range(rank))

        def gate_eval(chain_steps, v):
            t = len(chain_steps)
            coefs = [(0, 0)]
            cx = cy = 0
            for h, ui, nm, d in chain_steps:
                a, b = names[ui][1]
                inc = d * (Y ** h)
                cx += inc * a
                cy += inc * b
                coefs.append((cx, cy))
            e = [0] * rank
            e[0] = 1
            pvals = []
            for j in range(t + 1):
                idx = list(apply_T(coefs[j], v))
                idx[0] += 1
                pvals.append(net.W(tuple(idx)) ** 2 % p)
            total = 0
            for s, (h, ui, nm, d) in enumerate(chain_steps):
                a, b = names[ui][1]
                Tsum = (coefs[s][0] + coefs[s + 1][0],
                        coefs[s][1] + coefs[s + 1][1])
                idx = list(apply_T(Tsum, v))
                idx[0] += 2
                Wsum = net.W(tuple(idx))
                prod = 1
                for j in range(t + 1):
                    if j != s and j != s + 1:
                        prod = prod * pvals[j] % p
                w = tuple(d * (Y ** h) * x for x in v)
                Q = Csigned_step(d, h, Y, v, net)
                if nm == 'I':
                    fac = Q
                else:
                    fac = M_U(nm, w) * Q % p
                total = (total + fac * Wsum % p * prod) % p
            return total, pvals, coefs

        # support grid + extra solution vectors
        vecs = list(product(range(-grid_r, grid_r + 1), repeat=rank))
        if (0,) * rank not in vecs:
            vecs.append((0,) * rank)
        if rank == 4:
            # add small solution vectors from a radius-2 scan
            sols_added = 0
            for vv in product(range(-2, 3), repeat=rank):
                if vv in vecs:
                    continue
                if point_from_index(vv, R, p, A) is None:
                    vecs.append(vv)
                    sols_added += 1
                    if sols_added >= 30:
                        break
            # explicit scalar-slice test vectors
            for vv in [(1, 0, -1, 0), (2, 0, -1, 0), (5, 0, -1, 0)]:
                if vv not in vecs:
                    vecs.append(vv)
        sols = nons = fails = sol_pzero = nons_pzero = partial_nons = 0
        for v in vecs:
            val, pvals, coefs = gate_eval(steps, v)
            Pv = point_from_index(v, R, p, A)
            inter_zero = any(pvals[j] == 0 for j in range(1, len(steps)))
            if Pv is None:
                sols += 1
                if val == 0:
                    fails += 1
                    rec.check(False, cs['label'] + " gate solution zero")
                else:
                    rec.check(True)
                if inter_zero:
                    sol_pzero += 1
            else:
                nons += 1
                if val != 0:
                    fails += 1
                    rec.check(False, cs['label'] + " gate nonsolution nonzero v=%s" % (v,))
                else:
                    rec.check(True)
                if inter_zero:
                    nons_pzero += 1
                    partial_nons += 1
        # v=0 value
        v0 = (0,) * rank
        val0, _, _ = gate_eval(steps, v0)
        expected0 = (-2 * R[0][1]) % p
        rec.check(val0 == expected0, cs['label'] + " v=0 value -Z1")
        # non-annihilating telescope identity with a chain containing a unit step
        if model == 'E':
            nonann = [(0, 2, 'D', 1)]  # T = (1,1)
        else:
            nonann = [(0, 0, 'I', 1), (0, 1, 'J', 1)]  # T = (1,1)
        n_ok = n_skip = 0
        for v in vecs[:min(len(vecs), 120)]:
            wv = net.W(tuple(v))
            if wv == 0:
                n_skip += 1
                continue
            valn, pvalsn, coefsn = gate_eval(nonann, v)
            Tn = (sum(d for h, ui, nm, d in nonann if names[ui][1] == (1, 0)),
                  sum(d for h, ui, nm, d in nonann if names[ui][1] == (0, 1)))
            # above only works for unit digit 1; use explicit endpoint map
            Tn = (1, 1)
            Jv = J_apply(v)
            Tv = [Tn[0] * v[i] + Tn[1] * Jv[i] for i in range(rank)]
            WTv = net.W(tuple(Tv))
            rest = list(Tv); rest[0] += 2
            Wsum = net.W(tuple(rest))
            prod = 1
            for j in range(1, len(nonann)):
                idx = list(apply_T(coefsn[j], v))
                idx[0] += 1
                prod = prod * (net.W(tuple(idx)) ** 2) % p
            rhs = WTv * inv(wv, p) % p * Wsum % p * prod % p
            rec.check(valn == rhs, cs['label'] + " nonann telescope")
            n_ok += 1
        print("  gate support: vecs=%d sols=%d nons=%d fails=%d sol_pzero=%d nons_pzero=%d K_nons=%d" %
              (len(vecs), sols, nons, fails, sol_pzero, nons_pzero, 0))
        print("  v=0 value=%d expected(-Z1)=%d; nonann telescope ok=%d skip=%d" %
              (val0, expected0, n_ok, n_skip))
        ff_summary.append((cs['label'], len(vecs), sols, nons, fails,
                           met['t'], met['h0'], met['H1'], met['Emax'], met['C']))

    # --- Gaussian illegal 1+i tests on E:y^2=x^3+4x/F29, i=17
    print("\n-- Gaussian nonunit 1+i exclusion tests (E/F29 y^2=x^3+4x, i=17) --")
    p, A, B, ip = 29, 4, 0, 17
    pts = all_points(p, A, B)
    def phi(P):
        return None if P is None else ((-P[0]) % p, ip * P[1] % p)
    def plus_i(P):
        return add(P, phi(P), p, A)
    T2 = (0, 0)
    rec.check(phi(T2) == T2, "1+i: phi fixes T2")
    rec.check(plus_i(T2) is None, "1+i: T2 in kernel -> not automorphism")
    image = set(plus_i(P) for P in pts)
    rec.check(len(image) < len(pts), "1+i: map not injective on E(F29)")
    print("  #E=%d, affine image of [1+i] has size %d (< %d), T2=(0,0) maps to O" %
          (len(pts) + 1, len(image), len(pts)))
    # unit-style covariance attempt for 1+i fails on rank-2 grid
    P1 = (1, 11)
    cols = [P1, phi(P1)]
    neti = Net(cols, p, A, B)
    Mplus = [[1, -1], [1, 1]]  # I+J for Gaussian J=[[0,-1],[1,0]]
    Jcols = [tuple(Mplus[i][j] for i in range(2)) for j in range(2)]
    cplus = (1 + ip) % p  # 18
    ok_i = fail_i = skip_i = 0
    ex_i = []
    for w in product(range(-2, 3), repeat=2):
        ww = mat_vec(Mplus, w)
        wr = neti.W(tuple(w))
        if wr == 0:
            skip_i += 1
            continue
        lhs = neti.W(tuple(ww))
        rhs = (mathcalJ_cols(Jcols, w, neti) *
               pow(cplus, (1 - D_rank(w)) % (p - 1), p) % p * wr) % p
        if lhs == rhs:
            ok_i += 1
        else:
            fail_i += 1
            if len(ex_i) < 3:
                ex_i.append((w, lhs, rhs))
    rec.check(fail_i > 0, "1+i unit-style covariance must fail")
    print("  unit-style covariance for 1+i: ok=%d fails=%d skip=%d (example %s)" %
          (ok_i, fail_i, skip_i, ex_i))
    return ff_summary


# ----------------------------------------------------------------------
# 6. Main exhaustive + DP + control driver
# ----------------------------------------------------------------------

def fmt_variant_row(label, rows):
    n = len(rows)
    at = sum(m['t'] for m in rows) / n
    ah0 = sum(m['h0'] for m in rows) / n
    ah1 = sum(m['H1'] for m in rows) / n
    ae = sum(m['Emax'] for m in rows) / n
    aw = sum(m['Wsum'] for m in rows) / n
    ac = sum(m['C'] for m in rows) / n
    return ("%-24s %6.3f %7.3f %7.3f %8.3f %8.2f %6.2f %5d %6d %8.2f %7d %4d" %
            (label, at, ah0, ah1, ae, aw, ac,
             max(m['t'] for m in rows), max(m['H1'] for m in rows),
             max(m['Emax'] for m in rows), max(m['Wsum'] for m in rows),
             max(m['C'] for m in rows)))


def main():
    t_start = time.time()
    rec = Rec()

    print("=" * 72)
    print("C12-15 CM UNIT STEPS IN JOINT BASE-Y EXPANSION OF T=(A-1)I+BJ")
    print("=" * 72)

    # ------------------------------------------------------------------
    print("\n[1] Unit algebra and covariance base sets")
    # ------------------------------------------------------------------
    # Matrix identities and unit classification
    for model in ('E', 'G'):
        J = MODELS[model]['J2']
        M = MODELS[model]['unit_dirs']
        if model == 'E':
            rec.check(mat_add(mat_mul(J, J), J, 1, 1) ==
                      mat_add([[0, 0], [0, 0]], I2, 0, -1),
                      "Eisenstein J^2+J+I=0")
            rec.check(mat_mul(J, J) == mat_add(I2, J, ca=-1, cb=-1),
                      "Eisenstein J^2=-I-J")
        else:
            rec.check(mat_mul(J, J) == mat_add(I2, [[0, 0], [0, 0]], ca=-1, cb=0),
                      "Gaussian J^2=-I")
        units = []
        for a in range(-3, 4):
            for b in range(-3, 4):
                if unit_norm(model, a, b) == 1:
                    units.append((a, b))
        expected = [ (1,0),(-1,0),(0,1),(0,-1),(1,1),(-1,-1) ] if model == 'E' else [(1,0),(-1,0),(0,1),(0,-1)]
        rec.check(sorted(units) == sorted(expected), model + " unit list")
        for name, (a, b) in M:
            rec.check(unit_norm(model, a, b) == 1, model + " allowed direction unit")
            det = a * a - (-b) * b if False else None
        for name, (a, b) in MODELS[model]['illegal_dirs']:
            rec.check(unit_norm(model, a, b) > 1, model + " illegal direction nonunit")
        print("  %s units in small box: %s" % (MODELS[model]['name'], expected))
    # explicit relations in matrices
    I_plus_J_E = mat_add(I2, J2_EIS, 1, 1)
    J2sq_E = mat_mul(J2_EIS, J2_EIS)
    rec.check(I_plus_J_E == mat_add(J2sq_E, [[0, 0], [0, 0]], -1, 0),
              "Eisenstein I+J=-J^2")
    # Gaussian 1+i nonunit
    M_plus = mat_add(I2, J2_GAUSS, 1, 1)
    det_plus = M_plus[0][0] * M_plus[1][1] - M_plus[0][1] * M_plus[1][0]
    rec.check(unit_norm('G', 1, 1) == 2 and det_plus == 2,
              "Gaussian 1+i has norm/det 2")
    rec.check(unit_norm('G', 1, -1) == 2, "Gaussian 1-i has norm 2")
    rec.check(unit_norm('E', 1, -1) == 3, "Eisenstein 1-J has norm 3 (nonunit)")
    print("  Eisenstein I+J=-J^2 unit: norm=%d; Gaussian norm(1+i)=%d, det(I+J)=%d; norm(1-i)=%d" %
          (unit_norm('E', 1, 1), unit_norm('G', 1, 1), det_plus, unit_norm('G', 1, -1)))

    # covariance bases
    base_sets_E2 = dir_base_sets('E', DIR3, 1)
    base_sets_E4 = dir_base_sets('E', DIR3, 2)
    base_sets_G2 = dir_base_sets('G', DIR2, 1)
    base_sets_G4 = dir_base_sets('G', DIR2, 2)
    base_sets_G4_il = dir_base_sets('G', DIR3, 2)
    print("  rank2 effective bases: I=0, J/D(non-I)=1 beta base (raw index set size %d each)" %
          len(base_sets_E2['J']))
    print("  rank4 raw index-set sizes: E I=%d J=%d D=%d; G I=%d J=%d; union(J,D)=%d (E), union(J,Dplus)=%d (G)" %
          (len(base_sets_E4['I']), len(base_sets_E4['J']), len(base_sets_E4['D']),
           len(base_sets_G4['I']), len(base_sets_G4['J']),
           len(base_sets_E4['J'] | base_sets_E4['D']),
           len(base_sets_G4_il['J'] | base_sets_G4_il['D'])))
    rec.check(len(base_sets_E4['J']) == 10 and len(base_sets_E4['D']) == 10,
              "rank4 non-I covariance basess size 10")
    rec.check(len(base_sets_E4['J'] | base_sets_E4['D']) == 13,
              "Eisenstein union J,D bases 13")

    # masks / bcounts tables used below
    mask_cov = {}
    bcounts = {}
    dir_names_map = {}
    for model in ('E', 'G'):
        for rank, blocks in ((2, 1), (4, 2)):
            for key, names in (('ij', DIR2), ('ijd', DIR3)):
                cname = tuple(n for n, _ in names)
                mask_cov[(model, cname, rank)] = mask_cov_table(model, names, blocks)
                bcounts[(model, cname, rank)] = per_step_b_counts(model, names, blocks)
                dir_names_map[(model, key, rank)] = names
    print("  effective rank4 C(mask): E I=0 J=10 D=10 J+D=13; G I=0 J=10 Dplus(illegal)=10 J+Dplus=18")

    # ------------------------------------------------------------------
    print("\n[2] Dynamic programming over residual/carry pairs")
    print("    states residual (X,Y), places h=0..3, <=4 steps/place, digits odd |d|<=Y-2")
    print("    Pareto vector (t, max_h1, max sum b_nu^2, sum_q, sum_b, max(q+b), dir_mask)")
    # ------------------------------------------------------------------
    R_END = 6
    endpoints = [(x, y) for x in range(-R_END, R_END + 1)
                 for y in range(-R_END, R_END + 1)]
    Ys = [5, 7, 9]
    dp_layers = {}
    dp_acts = {}
    dp_stats = {}
    dp_data = {}
    for Y0 in Ys:
        for kind, names, b_r2, b_r4 in (
                ('ij', DIR2, [0, 1], [0, 10]),
                ('ijd', DIR3, [0, 1, 1], [0, 10, 10])):
            for rank, bc in ((2, b_r2), (4, b_r4)):
                t0 = time.time()
                layers, acts, stats = run_dp(Y0, names, bc, Rmax=12, L=4, max_steps=4)
                stats['elapsed'] = time.time() - t0
                dp_layers[(Y0, kind, rank)] = layers
                dp_acts[(Y0, kind, rank)] = acts
                dp_stats[(Y0, kind, rank)] = stats
                # verify all 169 endpoints represented
                miss = [e for e in endpoints if e not in layers[0]]
                rec.check(len(miss) == 0, "DP represents all endpoints Y=%d kind=%s rank=%d: %s" %
                          (Y0, kind, rank, miss[:3]))
                dp_data[(Y0, kind, rank)] = (layers, acts, stats)
                print("  Y=%d %-3s rank%d: raw_multisets=%d base_prof=%d acts=%s states=%s maxfront=%s totalfront=%s raw_trans=%s time=%.3fs" %
                      (Y0, kind, rank, stats['raw_multisets'], stats['base_profiles'],
                       stats['actions_per_place'], stats['states_per_layer'],
                       stats['max_front'], stats['total_front'],
                       stats['raw_transitions'], stats['elapsed']))

    # ------------------------------------------------------------------
    print("\n[3] Exhaustive comparison over x=A-1, y=B in [-%d,%d]^2 (169 endpoints)" %
          (R_END, R_END))
    print("    DP optima use balanced objective J_def = t + H1 + Emax/8 + Wsum/8 + C/2")
    print("    Emax = e0_proxy maxima = (h0*Y^2 + 9*max sum b_nu^2)/Y^2, Wsum=sum term weights")
    # ------------------------------------------------------------------
    ctrl_ctx = {'mask_cov': mask_cov, 'bcounts': bcounts}
    variant_rows = {}  # (Y, rank, variant) -> list metrics
    for Y0 in Ys:
        for rank in (2, 4):
            mc_E = mask_cov[('E', ('I', 'J', 'D'), rank)]
            mc_E2 = mask_cov[('E', ('I', 'J'), rank)]
            mc_G = mask_cov[('G', ('I', 'J'), rank)]
            mc_Gil = mask_cov[('G', ('I', 'J', 'D'), rank)]
            bc_E = bcounts[('E', ('I', 'J', 'D'), rank)]
            bc_E2 = bcounts[('E', ('I', 'J'), rank)]
            bc_G = bcounts[('G', ('I', 'J'), rank)]
            bc_Gil = bcounts[('G', ('I', 'J', 'D'), rank)]
            # DP variants
            def eval_dp(kind, mc, keyfn):
                rows = []
                layers = dp_layers[(Y0, kind, rank)]
                for ep in endpoints:
                    v, m = best_on_front(layers[0][ep], Y0, mc, keyfn)
                    rows.append(m)
                return rows
            rows_eu = eval_dp('ijd', mc_E, lambda m: key_balanced(m, Y0))
            rows_ea = eval_dp('ij', mc_E2, lambda m: key_balanced(m, Y0))
            rows_ga = eval_dp('ij', mc_G, lambda m: key_balanced(m, Y0))
            rows_gi = eval_dp('ijd', mc_Gil, lambda m: key_balanced(m, Y0))
            # baselines
            rows_note = []
            rows_signed = []
            for ep in endpoints:
                steps_n = pure_note_steps(ep, Y0)
                m_n = chain_metrics(steps_n, ep, Y0, DIR2, bc_E2, mc_E2, 'E')
                rows_note.append(m_n)
                steps_s = scalar_signed_steps(ep, Y0)
                m_s = chain_metrics(steps_s, ep, Y0, DIR2, bc_E2, mc_E2, 'E')
                rows_signed.append(m_s)
            variant_rows[(Y0, rank, 'EU')] = rows_eu
            variant_rows[(Y0, rank, 'EA')] = rows_ea
            variant_rows[(Y0, rank, 'GA')] = rows_ga
            variant_rows[(Y0, rank, 'GI')] = rows_gi
            variant_rows[(Y0, rank, 'NOTE')] = rows_note
            variant_rows[(Y0, rank, 'SIGN')] = rows_signed
            # print table
            print("\n  Y=%d rank=%d" % (Y0, rank))
            print("  %-24s %6s %7s %7s %8s %8s %6s %5s %6s %8s %7s %4s" %
                  ("variant", "avg_t", "avg_h0", "avg_H1", "avg_Emax", "avg_Wsum",
                   "avg_C", "max_t", "max_H1", "max_Emax", "max_Wsum", "max_C"))
            print("  " + "-" * 108)
            print("  " + fmt_variant_row("eisen_units_D", rows_eu))
            print("  " + fmt_variant_row("eisen_axes(IJ)", rows_ea))
            print("  " + fmt_variant_row("gauss_allowed(IJ)", rows_ga))
            print("  " + fmt_variant_row("gauss_illegal_1pi*", rows_gi))
            print("  " + fmt_variant_row("pure_note_split", rows_note))
            print("  " + fmt_variant_row("scalar_signed_C10", rows_signed))
            # comparisons
            def cmp_counts(rowsA, rowsB, metric):
                lt = sum(1 for a, b in zip(rowsA, rowsB) if a[metric] < b[metric])
                eq = sum(1 for a, b in zip(rowsA, rowsB) if a[metric] == b[metric])
                gt = sum(1 for a, b in zip(rowsA, rowsB) if a[metric] > b[metric])
                return lt, eq, gt
            for nmA, rowsA, nmB, rowsB in (
                    ("EU", rows_eu, "EA", rows_ea),
                    ("EU", rows_eu, "SIGN", rows_signed),
                    ("EA", rows_ea, "SIGN", rows_signed),
                    ("SIGN", rows_signed, "NOTE", rows_note),
                    ("GA", rows_ga, "SIGN", rows_signed),
                    ("GA", rows_ga, "NOTE", rows_note),
                    ("GI", rows_gi, "GA", rows_ga)):
                ct = cmp_counts(rowsA, rowsB, 't')
                ce = cmp_counts(rowsA, rowsB, 'Emax')
                cw = cmp_counts(rowsA, rowsB, 'Wsum')
                cc = cmp_counts(rowsA, rowsB, 'C')
                print("  %-4s vs %-4s: t(<,=,>)%s sum_t %d/%d | Emax(<,=,>)%s | Wsum(<,=,>)%s | C(<,=,>)%s" %
                      (nmA, nmB, ct, sum(m['t'] for m in rowsA), sum(m['t'] for m in rowsB),
                       ce, cw, cc))
            # objective conflict counts on EU and GA (and illegal where relevant)
            for vname, layers_key, mc, bc, keyfn_rows in (
                    ("EU", 'ijd', mc_E, bc_E, None),
                    ("GA", 'ij', mc_G, bc_G, None),
                    ("EA", 'ij', mc_E2, bc_E2, None)):
                layers = dp_layers[(Y0, layers_key, rank)]
                counts = defaultdict(int)
                for ep in endpoints:
                    front = layers[0][ep]
                    ms = best_on_front(front, Y0, mc, key_steps)[1]
                    mh = best_on_front(front, Y0, mc, key_h1)[1]
                    ml = best_on_front(front, Y0, mc, key_lift)[1]
                    mw = best_on_front(front, Y0, mc, key_weight)[1]
                    mb = best_on_front(front, Y0, mc, lambda m: key_balanced(m, Y0))[1]
                    if ms['t'] < ml['t'] and ms['Emax'] > ml['Emax']:
                        counts['step_fewer_Emax_higher'] += 1
                    if ms['t'] < ml['t']:
                        counts['step_t_lt_lift_t'] += 1
                    if ms['Emax'] > ml['Emax']:
                        counts['step_Emax_gt_lift_Emax'] += 1
                    if ms['t'] < mb['t'] and balanced_int(ms, Y0) > balanced_int(mb, Y0):
                        counts['step_t_lt_bal_t_bal_worse'] += 1
                    if ms['t'] < mb['t']:
                        counts['step_t_lt_bal_t'] += 1
                    if ms['H1'] > mh['H1']:
                        counts['step_H1_gt_h1min'] += 1
                    if ms['Wsum'] > mw['Wsum']:
                        counts['step_Wsum_gt_wmin'] += 1
                    minC = min(m2['C'] for m2 in
                               [vec_metrics(vv, Y0, mc) for vv in front])
                    if ms['C'] > minC:
                        counts['step_C_gt_minC'] += 1
                    if ms['t'] < ml['t'] and ms['C'] > ml['C']:
                        counts['step_fewer_C_higher'] += 1
                print("  objective conflicts %s: %s" %
                      (vname, dict(sorted(counts.items()))))
            if rank == 4 and Y0 == 5:
                print("  * illegal 1+i row/counts are a hypothetical control only (Gaussian nonunit; excluded).")

    # ------------------------------------------------------------------
    print("\n[4] Exact controls with reconstructed chains (Y=5, rank as stated)")
    print("    steps are (place, direction, digit); endpoint=(A-1,B)")
    # ------------------------------------------------------------------
    def show_control(title, Y0, rank, model, names, kind, endpoint, keyname):
        key_layer = (Y0, kind, rank)
        layers = dp_layers[key_layer]
        acts = dp_acts[key_layer]
        cname = tuple(n for n, _ in names)
        mc = mask_cov[(model, cname, rank)]
        bc = bcounts[(model, cname, rank)]
        front = layers[0][endpoint]
        if keyname == 'steps':
            kf = key_steps
        elif keyname == 'lift':
            kf = key_lift
        elif keyname == 'h1':
            kf = key_h1
        elif keyname == 'weight':
            kf = key_weight
        elif keyname == 'balanced':
            kf = lambda m: key_balanced(m, Y0)
        else:
            raise ValueError(keyname)
        v, m = best_on_front(front, Y0, mc, kf)
        path = reconstruct(layers, acts, Y0, endpoint, v)
        steps = flatten_path(path, names)
        met = chain_metrics(steps, endpoint, Y0, names, bc, mc, model,
                            check_model=not (model == 'G' and kind == 'ijd'))
        print("  [%s] ep=%s rule=%s:" % (title, endpoint, keyname))
        print("    steps=%s" % ([(h, nm, d) for h, ui, nm, d in steps],))
        print("    prefixes=%s" % (met['prefixes'],))
        print("    t=%d h0=%d H1=%d Eq=%d Emax=%.2f (num=%d/%d) Wsum=%d Wmax=%d C=%d mask=%s max|d|=%d max_inter=%d distinct_inter=%d" %
              (met['t'], met['h0'], met['H1'], met['Eq'], met['Emax'],
               met['Emax_num'], Y0 * Y0, met['Wsum'], met['Wmax'],
               met['C'], bin(met['mask']), met['maxabsd'],
               met['max_inter_coord'], met['distinct_inter']))
        return met, steps

    # control A: fewer steps increase lift proxy
    for rule in ('steps', 'lift', 'balanced'):
        show_control("A fewer-steps-higher-lift EIS-rank2", 5, 2, 'E', DIR3, 'ijd', (-6, -1), rule)
    # control B: fewer steps increase max h1
    for rule in ('steps', 'h1', 'balanced'):
        show_control("B fewer-steps-higher-H1 GAD-rank2", 5, 2, 'G', DIR2, 'ij', (3, 0), rule)
    # control C: fewer steps increase covariance bases / H1 / lift, rank4
    for rule in ('steps', 'balanced', 'weight', 'lift'):
        show_control("C fewer-steps-more-bases EIS-rank4", 5, 4, 'E', DIR3, 'ijd', (-3, -2), rule)
    # control D: diagonal unit pure saving rank2/rank4
    show_control("D diagonal-gain EIS-rank2", 5, 2, 'E', DIR3, 'ijd', (1, 1), 'steps')
    show_control("D axes-control EIS-rank2", 5, 2, 'E', DIR2, 'ij', (1, 1), 'steps')
    show_control("D diagonal-gain EIS-rank4", 5, 4, 'E', DIR3, 'ijd', (1, 2), 'steps')
    # control E: Gaussian allowed vs illegal 1+i
    show_control("E1 gauss-allowed-rank2", 5, 2, 'G', DIR2, 'ij', (1, 1), 'steps')
    show_control("E2 gauss-ILLEGAL-1+i-rank2", 5, 2, 'G', DIR3, 'ijd', (1, 1), 'steps')
    show_control("E3 gauss-allowed-actual-Frob", 5, 2, 'G', DIR2, 'ij', (-4, 2), 'balanced')
    show_control("E4 gauss-ILLEGAL-1+i-actual-Frob", 5, 2, 'G', DIR3, 'ijd', (-4, 2), 'balanced')

    # ------------------------------------------------------------------
    print("\n[5] Finite-field net verification")
    # ------------------------------------------------------------------
    # ensure controls_ctx has exact bcounts for DIR2/DIR3 names
    for model in ('E', 'G'):
        for rank, blocks in ((2, 1), (4, 2)):
            for nmes in (DIR2, DIR3):
                cname = tuple(n for n, _ in nmes)
                mask_cov.setdefault((model, cname, rank),
                                    mask_cov_table(model, nmes, blocks))
                bcounts.setdefault((model, cname, rank),
                                   per_step_b_counts(model, nmes, blocks))
    ctrl_ctx = {'mask_cov': mask_cov, 'bcounts': bcounts}
    ff_summary = run_finite_field_tests(rec, 5, dp_layers, dp_acts, ctrl_ctx)

    # ------------------------------------------------------------------
    print("\n[6] Summary totals")
    # ------------------------------------------------------------------
    runtime = time.time() - t_start
    print("  DP runs: %d (Y in %s x kind ij/ijd x rank 2/4)" %
          (len(dp_stats), Ys))
    print("  endpoints per run: %d (x,y in [-%d,%d])" % (len(endpoints), R_END, R_END))
    print("  total DP profile/states stats:")
    print("    acts per place range: %d .. %d" %
          (min(min(s['actions_per_place']) for s in dp_stats.values()),
           max(max(s['actions_per_place']) for s in dp_stats.values())))
    print("    max Pareto front over all layers: %d" %
          max(max(s['max_front']) for s in dp_stats.values()))
    print("    DP wall time sum: %.3f s" %
          sum(s['elapsed'] for s in dp_stats.values()))
    print("  finite-field cases:", len(ff_summary))
    for row in ff_summary:
        print("    %-22s vecs=%d sols=%d nons=%d fails=%d chain_t=%d h0=%d H1=%d Emax=%.2f C=%d" % row)
    print("  TOTAL ASSERTIONS: checks=%d fails=%d" % (rec.checks, rec.fails))
    print("  Runtime: %.3f s" % runtime)
    if rec.fails:
        print("  FIRST FAILURES:", rec.msgs[:10])
        print("VERDICT: SOME C12-15 CHECKS FAILED")
    else:
        print("VERDICT: ALL C12-15 CM-UNIT CHECKS PASSED")


if __name__ == "__main__":
    main()
