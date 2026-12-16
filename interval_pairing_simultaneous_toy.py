#!/usr/bin/env python3
"""
interval_pairing_simultaneous_toy.py

Follow-up Priority 3 toy study closing the audit-identified missing control
family: simultaneous orderings of the involutions
    I_0(P) = -P,   I_G(P) = G-P,   I_Q(P) = Q-P,
together with the translation T_G(P) = P+G, on the prime-order prime-field
toys T101, T211, T1009.

For every ordering we measure exact maximal monotone-run counts / minimal
affine interval-pair counts r for each permutation, their common
interval-pairing/joint refinement complexity R_joint, shared breakpoints,
and the composition identity T_G = I_G o I_0 (bound r_T <= r_0 + r_G - 1).
We test the same seven natural/public orderings as interval_pairing_toy.py,
plus public involution-folded and combined-key orderings built from the
involutions.

All sorted point tables and full-arrays below are DIAGNOSTIC ONLY and
explicitly inadmissible as an algorithm (Theta(n) memory/time; they
materialize the orbit/rank table).  No O(n^(1/3)) or ECDLP claim is made.
The AHT orbit algorithm is a cited downstream oracle, not executed here.

Run (ASCII stdout; UTF-8/ASCII file without BOM):
    cmd /c python interval_pairing_simultaneous_toy.py > interval_pairing_simultaneous_output.txt
"""

import itertools
import math
import os
import platform
import random
import sys
import time

SEED = 20261215
RANDOM_CONTROL_TRIALS = 40
GENERATOR_SHIFTS = (1, 2, 5)  # G, 2G, 5G

# Public fixtures (same as interval_pairing_toy.py)
# (name, p, a, b, n, G, fixture_Q)
FIXTURES = [
    ("T101", 101, 59, 6, 107, (78, 4), (28, 28)),
    ("T211", 211, 166, 158, 227, (155, 121), (79, 79)),
    ("T1009", 1009, 1, 14, 1013, (0, 425), (779, 357)),
]

NATURAL_ORDERS = [
    "lex_affine_xy",
    "lex_affine_yx",
    "lex_projective_xyz",
    "lex_projective_zyx",
    "morton_xy",
    "slope_external_offcurve",
    "recursive_affine_lines",
]

SIM_ORDERS = [
    "sim_fold_neg_x",
    "sim_fold_neg_y2",
    "sim_fold_neg_by_IGxmin",
    "sim_fold_neg_by_IGxsum",
    "sim_fold_IG_xmin",
    "sim_fold_IG_xmax",
    "sim_fold_IG_xsum",
    "sim_fold_IG_xprod",
    "sim_fold_IG_slope",
    "sim_fold_IG_ysum",
    "sim_both_xsum_x",
    "sim_both_lexmin_x",
]

ORDER_NAMES = NATURAL_ORDERS + SIM_ORDERS
SCALAR_ORDER = "scalar_orbit_control"
ALT_SLOPE_ORDER = "slope_external_offcurve_yx_tie"

# ---------------------------------------------------------------------------
# Elliptic curve arithmetic (exact, small toys)
# ---------------------------------------------------------------------------


def point_add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def point_neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def scalar_mul(k, P, p, a):
    R = None
    A = P
    while k:
        if k & 1:
            R = point_add(R, A, p, a)
        A = point_add(A, A, p, a)
        k >>= 1
    return R


def on_curve(P, p, a, b):
    if P is None:
        return True
    x, y = P
    return (y * y - (x * x * x + a * x + b)) % p == 0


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


def count_curve_points(p, a, b):
    """#E(F_p) via Legendre symbol sum (diagnostic small-p exact count)."""
    cnt = 1  # O
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            cnt += 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            cnt += 2
    return cnt


def build_orbit(p, a, b, n, G):
    assert is_prime(p) and is_prime(n)
    assert (-16 * (4 * a ** 3 + 27 * b ** 2)) % p != 0
    assert on_curve(G, p, a, b)
    assert count_curve_points(p, a, b) == n
    pts = [None]
    R = None
    for _ in range(1, n):
        R = point_add(R, G, p, a)
        pts.append(R)
    assert point_add(pts[-1], G, p, a) is None, "n*G != O"
    assert len(set(pts)) == n, "orbit not injective"
    assert all(on_curve(P, p, a, b) for P in pts)
    index = {P: j for j, P in enumerate(pts)}
    return pts, index


# ---------------------------------------------------------------------------
# Baseline natural/public orderings (identical definitions to
# interval_pairing_toy.py; tie-breaks are documented explicitly)
# ---------------------------------------------------------------------------


def find_external_offcurve_point(p, a, b):
    for u in range(p):
        rhs = (u * u * u + a * u + b) % p
        for v in range(p):
            if (v * v - rhs) % p != 0:
                return (u, v)
    raise RuntimeError("no off-curve point?")


def interleave_bits(x, y, B):
    key = 0
    for t in range(B - 1, -1, -1):
        key = (key << 1) | ((x >> t) & 1)
        key = (key << 1) | ((y >> t) & 1)
    return key


def affine_line_params(p, depth):
    """Public deterministic affine lines y - m*x - c = 0 mod p."""
    params = []
    for j in range(depth):
        m = (1000003 + 9176 * j + 37 * j * j) % p
        c = (2000003 + 7919 * j + 101 * j * j * j) % p
        if m == 0 and c == 0:
            c = 1
        params.append((m, c))
    return params


def build_natural_order(name, pts, p, a, b, n, ext, depth, line_params):
    """Return order[pos] = scalar j, plus metadata.

    Exact key definitions / tie-breaks:
      lex_affine_xy:  O -> (1,0,0) last; finite P=(x,y) -> (0,x,y).
      lex_affine_yx:  O -> (1,0,0) last; finite -> (0,y,x).
      lex_projective_xyz: homogeneous (x,y,1) for finite, (0,1,0) for O;
                      plain lexicographic tuple.  (O key is (0,1,0), so O is
                      placed before finite points with x=0, y>1, not last.)
      lex_projective_zyx: key (1,y,x) for finite, (0,1,0) for O; O first.
      morton_xy:      B=(p-1).bit_length(); MSB-first interleave of x then y
                      bits; key (0,interleave); O -> (1,0) last.
      slope_external_offcurve: R0=(u,v) first lex off-curve point (all three
                      fixtures give (0,0)).  Finite x!=u -> (0,0,s,x,y) where
                      s=(y-v)/(x-u) mod p; finite x==u (vertical line) ->
                      (0,1,0,y,x); O -> (1,0,0,0,0) last.
                      FINITE EQUAL-SLOPE TIES ARE BROKEN BY (x,y); vertical
                      ties by (y,x).
      recursive_affine_lines: depth ceil(log2 n) lines
                      y - m_j x - c_j = 0 with
                      m_j = (1000003+9176*j+37*j^2) mod p,
                      c_j = (2000003+7919*j+101*j^3) mod p
                      (if m_j=c_j=0 set c_j=1); bit_j=0 if
                      residue <= (p-1)//2 else 1; key (0,code,x,y); O ->
                      (1,0,0,0) last.  Within a sign-code cell ties break by
                      (x,y).
    """
    keys = [None] * n
    u, v = ext
    B = (p - 1).bit_length()
    meta = {}
    for j, P in enumerate(pts):
        if P is None:
            if name in ("lex_affine_xy", "lex_affine_yx"):
                k = (1, 0, 0)
            elif name in ("lex_projective_xyz", "lex_projective_zyx"):
                k = (0, 1, 0)
            elif name == "morton_xy":
                k = (1, 0)
            elif name == "slope_external_offcurve":
                k = (1, 0, 0, 0, 0)
            elif name == "recursive_affine_lines":
                k = (1, 0, 0, 0)
            else:
                raise ValueError(name)
            keys[j] = k
            continue
        x, y = P
        if name == "lex_affine_xy":
            k = (0, x, y)
        elif name == "lex_affine_yx":
            k = (0, y, x)
        elif name == "lex_projective_xyz":
            k = (x, y, 1)
        elif name == "lex_projective_zyx":
            k = (1, y, x)
        elif name == "morton_xy":
            k = (0, interleave_bits(x, y, B))
        elif name == "slope_external_offcurve":
            if x == u:
                k = (0, 1, 0, y, x)
            else:
                s = (y - v) * pow((x - u) % p, -1, p) % p
                k = (0, 0, s, x, y)
        elif name == "recursive_affine_lines":
            code = 0
            for (m, c) in line_params:
                rr = (y - m * x - c) % p
                bit = 0 if rr <= (p - 1) // 2 else 1
                code = (code << 1) | bit
            k = (0, code, x, y)
            meta.setdefault("codes", []).append(code)
        else:
            raise ValueError(name)
        keys[j] = k
    order = sorted(range(n), key=lambda j: keys[j])
    if name == "recursive_affine_lines":
        codes = meta.pop("codes")
        counts = {}
        for c in codes:
            counts[c] = counts.get(c, 0) + 1
        meta["cells"] = len(counts)
        meta["max_leaf"] = max(counts.values())
    else:
        meta = {"cells": None, "max_leaf": None}
    return order, meta


def build_natural_order_alt_slope_yx(pts, p, a, b, n, ext):
    """Tie-break sensitivity control: same slope key but finite equal-slope
    ties broken by (y,x) instead of (x,y).  Not a primary ordering."""
    u, v = ext
    keys = [None] * n
    for j, P in enumerate(pts):
        if P is None:
            keys[j] = (1, 0, 0, 0, 0)
            continue
        x, y = P
        if x == u:
            keys[j] = (0, 1, 0, y, x)
        else:
            s = (y - v) * pow((x - u) % p, -1, p) % p
            keys[j] = (0, 0, s, y, x)
    return sorted(range(n), key=lambda j: keys[j])


# ---------------------------------------------------------------------------
# Public simultaneous-involution orderings
# ---------------------------------------------------------------------------

def pt_lex(P):
    """Canonical diagnostic point total order used inside fold/key
    constructions: O -> (-1,-1) (smallest), finite P -> (x,y)."""
    return (-1, -1) if P is None else P


def involution_point(P, Rpt, p, a):
    """I_R(P) = R - P for Rpt = point R (None means O)."""
    if Rpt is None:
        return point_neg(P, p)
    if P is None:
        return Rpt
    return point_add(Rpt, point_neg(P, p), p, a)


def pair_key_IG(kind, P, Q, p):
    """Symmetric public key for the I_G-pair {P, Q=G-P}.  Returns a tuple
    (flag, value) where finite pairs have flag 0 and the unique pair
    containing O has sentinel flag 1 (sorted after all finite pairs).
    kind: xmin, xmax, xsum, xprod, slope, ysum, lexmin."""
    if P is None or Q is None:
        return (1, 0)
    x1, y1 = P
    x2, y2 = Q
    if kind == "xmin":
        return (0, min(x1, x2))
    if kind == "xmax":
        return (0, max(x1, x2))
    if kind == "xsum":
        return (0, (x1 + x2) % p)
    if kind == "xprod":
        return (0, (x1 * x2) % p)
    if kind == "slope":
        den = (x1 - x2) % p
        if den == 0:
            return (0, 0)
        return (0, (y1 - y2) * pow(den, -1, p) % p)
    if kind == "ysum":
        return (0, (y1 + y2) % p)
    if kind == "lexmin":
        return (0, min(pt_lex(P), pt_lex(Q)))
    raise ValueError(kind)


def build_sim_order(name, pts, p, a, b, n, G):
    """Build a public involution-aware order from point coordinates and
    group law (no DLP used in the definition; the diagnostic script uses
    scalar labels only to materialize the sorted point table).

    Fold construction for an involution I_R with unique fixed point
    F_R=[inv2*R]G (inv2=(n+1)/2 mod n):
      * one canonical representative P_k per 2-element orbit {P, I_R(P)}
        (fixed point excluded), chosen by pt_lex minimum;
      * pairs sorted by (pair key, pt_lex(representative));
      * sequence: P_1,...,P_m, F_R, I_R(P_m),...,I_R(P_1).
    This makes the induced position permutation of I_R exactly the full
    reversal i -> n-1-i, hence r(I_R)=1 (one affine pair, orientation -1).

    Keys:
      sim_fold_neg_x / sim_fold_neg_y2: fold I_0, pair key from the rep:
          x, or y^2 mod p.
      sim_fold_neg_by_IGxmin / ...xsum: fold I_0, neg-pair sorted by the
          I_G-pair key (xmin or xsum) evaluated at the canonical neg rep.
      sim_fold_IG_<kind>: fold I_G, pair key kind in
          {xmin,xmax,xsum,xprod,slope,ysum}.
      sim_both_xsum_x: sort points by (h_IG_xsum(P), pt_lex(P)).
      sim_both_lexmin_x: sort points by (h_IG_lexmin(P), pt_lex(P)).
    All ties are broken by pt_lex (or (key, pt_lex) as stated)."""
    inv2 = (n + 1) // 2
    Gpt = G
    Rscalar = None
    kind = None

    if name.startswith("sim_fold_neg_"):
        Rscalar = 0
        if name == "sim_fold_neg_x":
            def rep_key(P):
                return (1, 0) if P is None else (0, P[0])
        elif name == "sim_fold_neg_y2":
            def rep_key(P):
                return (1, 0) if P is None else (0, (P[1] * P[1]) % p)
        elif name == "sim_fold_neg_by_IGxmin":
            def rep_key(P):
                if P is None:
                    return (1, 0)
                return pair_key_IG("xmin", P, involution_point(P, Gpt, p, a), p)
        elif name == "sim_fold_neg_by_IGxsum":
            def rep_key(P):
                if P is None:
                    return (1, 0)
                return pair_key_IG("xsum", P, involution_point(P, Gpt, p, a), p)
        else:
            raise ValueError(name)
    elif name.startswith("sim_fold_IG_"):
        Rscalar = 1
        kind = name[len("sim_fold_IG_"):]
        if kind not in ("xmin", "xmax", "xsum", "xprod", "slope", "ysum"):
            raise ValueError(name)

        def rep_key(P, Q):
            return pair_key_IG(kind, P, Q, p)
    elif name in ("sim_both_xsum_x", "sim_both_lexmin_x"):
        # Direct combined-key order (no fold)
        keys = []
        for j, P in enumerate(pts):
            Pg = involution_point(P, Gpt, p, a)
            if name == "sim_both_xsum_x":
                hG = pair_key_IG("xsum", P, Pg, p)
            else:
                hG = pair_key_IG("lexmin", P, Pg, p)
            keys.append((hG, pt_lex(P), j))
        keys.sort(key=lambda t: (t[0], t[1]))
        return [j for _, _, j in keys], {"fold": None}
    else:
        raise ValueError(name)

    # Fold construction
    Rpt = pts[Rscalar]
    fixed_j = (Rscalar * inv2) % n
    seen = {fixed_j}
    reps = []
    for j in range(n):
        if j in seen:
            continue
        k = (Rscalar - j) % n
        seen.add(j)
        seen.add(k)
        P = pts[j]
        Q = pts[k]
        assert involution_point(P, Rpt, p, a) == Q or (P is None and Q == Rpt)
        if pt_lex(Q) < pt_lex(P):
            rep, part = k, j
            Pr, Qr = Q, P
        else:
            rep, part = j, k
            Pr, Qr = P, Q
        if Rscalar == 0:
            h = rep_key(Pr)
        else:
            h = rep_key(Pr, Qr)
        reps.append((h, pt_lex(Pr), rep, part))
    reps.sort(key=lambda t: (t[0], t[1]))
    seq = [t[2] for t in reps] + [fixed_j] + [t[3] for t in reversed(reps)]
    assert len(seq) == n and len(set(seq)) == n
    # Verify the folded involution is exactly full reversal on positions
    pos = [0] * n
    for i, j in enumerate(seq):
        pos[j] = i
    for i, j in enumerate(seq):
        k = (Rscalar - j) % n
        assert pos[k] == n - 1 - i
    return seq, {"fold": name}


# ---------------------------------------------------------------------------
# Permutation run / breakpoint / pair measurements
# ---------------------------------------------------------------------------


def is_permutation(pi):
    n = len(pi)
    seen = [False] * n
    for x in pi:
        if x < 0 or x >= n or seen[x]:
            return False
        seen[x] = True
    return True


def is_single_cycle(pi):
    n = len(pi)
    seen = [False] * n
    x = 0
    cnt = 0
    while not seen[x]:
        seen[x] = True
        cnt += 1
        x = pi[x]
    return cnt == n and x == 0


def is_involution_one_fp(pi):
    n = len(pi)
    fps = 0
    for i, y in enumerate(pi):
        if not (0 <= y < n) or pi[y] != i:
            return False, -1
        if y == i:
            fps += 1
    return fps == 1, fps


def greedy_runs(pi):
    """Maximal monotone runs (a,b,orientation), pi(x+1)-pi(x)==orient."""
    n = len(pi)
    runs = []
    i = 0
    while i < n:
        if i == n - 1:
            runs.append((i, i, 0))
            break
        d = pi[i + 1] - pi[i]
        if d not in (1, -1):
            runs.append((i, i, 0))
            i += 1
            continue
        j = i
        while j + 1 < n and pi[j + 1] - pi[j] == d:
            j += 1
        runs.append((i, j, d))
        i = j + 1
    return runs


def metrics(pi):
    """Exact maximal monotone-run count r, adjacency count A, breakpoint set
    B={i in [0,n-2]: |pi(i+1)-pi(i)| != 1}, and run orientation counts.

    Lemma: r = n - A = 1 + |B|; adjacency edges of sign +/-1 cannot change
    sign consecutively for an injective pi, so runs are path components."""
    n = len(pi)
    assert is_permutation(pi)
    A = 0
    bp = set()
    for i in range(n - 1):
        d = pi[i + 1] - pi[i]
        if d == 1 or d == -1:
            A += 1
        else:
            bp.add(i)
    r = 1 + len(bp)
    assert r == n - A, (r, n - A)
    runs = greedy_runs(pi)
    assert len(runs) == r
    assert sum(bb - aa + 1 for aa, bb, _ in runs) == n
    # verify breakpoints correspond exactly to run boundaries
    bp2 = set()
    for idx in range(len(runs) - 1):
        bp2.add(runs[idx][1])
    assert bp == bp2, (len(bp), len(bp2))
    nplus = sum(1 for aa, bb, oo in runs if oo == 1)
    nminus = sum(1 for aa, bb, oo in runs if oo == -1)
    nsing = sum(1 for aa, bb, oo in runs if oo == 0)
    return {"r": r, "A": A, "bp": bp, "runs": runs,
            "nplus": nplus, "nminus": nminus, "nsing": nsing}


def pairings_from_runs(pi):
    return [(a, b, pi[a], (o if o in (1, -1) else 1))
            for a, b, o in greedy_runs(pi)]


def verify_pairings(pairs, pi):
    n = len(pi)
    dom = []
    img = []
    for (a, b, c, s) in pairs:
        assert 0 <= a <= b < n and s in (1, -1)
        for x in range(a, b + 1):
            y = c + s * (x - a)
            assert 0 <= y < n and pi[x] == y
            dom.append(x)
            img.append(y)
    assert sorted(dom) == list(range(n))
    assert sorted(img) == list(range(n))


def delete_domain_edge(pairs, z, pi):
    new = []
    found = False
    for (a, b, c, s) in pairs:
        if not (a <= z <= b):
            new.append((a, b, c, s))
            continue
        found = True
        fz = pi[z]
        assert fz == c + s * (z - a)
        if a <= z - 1:
            new.append((a, z - 1, c, s))
        if z + 1 <= b:
            new.append((z + 1, b, fz + s, s))
    assert found
    return new


def component_size_from_pairs(pairs, n, start):
    adj = [[] for _ in range(n)]
    for (a, b, c, s) in pairs:
        for x in range(a, b + 1):
            y = c + s * (x - a)
            if x != y:
                adj[x].append(y)
                adj[y].append(x)
    seen = [False] * n
    seen[start] = True
    stack = [start]
    size = 0
    while stack:
        u = stack.pop()
        size += 1
        for w in adj[u]:
            if not seen[w]:
                seen[w] = True
                stack.append(w)
    return size


def pos_of(order):
    n = len(order)
    pos = [0] * n
    for i, j in enumerate(order):
        pos[j] = i
    return pos


def scalar_pi(order, pos, fn):
    return [pos[fn(order[i])] for i in range(len(order))]


def joint_complexity(mets, names):
    """Common-refinement count R_joint = 1 + |union B_g| and pairwise shared
    breakpoints.  All maps are affine with slope +/-1 on each of the
    R_joint intervals (length-1 intervals are trivially affine singleton
    pairs).  overlap_excess = sum_g(r_g-1) - |union| counts multiple
    breakpoint coincidences."""
    union = set()
    for nm in names:
        union |= mets[nm]["bp"]
    R = 1 + len(union)
    inter = {}
    for ia in range(len(names)):
        for ib in range(ia + 1, len(names)):
            a_, b_ = names[ia], names[ib]
            inter[a_ + "&" + b_] = len(mets[a_]["bp"] & mets[b_]["bp"])
    sum_r = sum(mets[nm]["r"] for nm in names)
    excess = sum(mets[nm]["r"] - 1 for nm in names) - len(union)
    return {"R": R, "shared": inter, "sum_r": sum_r,
            "overlap_excess": excess}


def mean_sd(xs):
    m = sum(xs) / len(xs)
    var = sum((x - m) ** 2 for x in xs) / len(xs)
    return m, math.sqrt(var)


# ---------------------------------------------------------------------------
# Controls: random permutations/cycles/involutions/dihedral orderings
# ---------------------------------------------------------------------------


def random_uniform_perm(n, rng):
    p = list(range(n))
    rng.shuffle(p)
    return p


def random_n_cycle(n, rng):
    verts = list(range(1, n))
    rng.shuffle(verts)
    seq = [0] + verts
    pi = [0] * n
    for i in range(n):
        pi[seq[i]] = seq[(i + 1) % n]
    return pi


def random_involution_one_fp(n, rng):
    """Uniform random involution on {0..n-1} with exactly one fixed point."""
    assert n % 2 == 1
    fixed = rng.randrange(n)
    rest = [i for i in range(n) if i != fixed]
    rng.shuffle(rest)
    pi = [0] * n
    pi[fixed] = fixed
    for t in range(0, n - 1, 2):
        u, v = rest[t], rest[t + 1]
        pi[u] = v
        pi[v] = u
    return pi


def random_dihedral_order_stats(n, q_scalar, rng):
    """Conjugate the fixed dihedral action on Z/n (T:j->j+1, I0:j->-j,
    IG:j->1-j, IQ:j->q-j) by a uniform random ordering a (order[pos]=a[pos];
    induced position permutation pi[i]=a^{-1}(M(a[i]))).  Returns r metrics
    for the four maps and R_joint."""
    a = list(range(n))
    rng.shuffle(a)
    pos = pos_of(a)
    mT = metrics([pos[(a[i] + 1) % n] for i in range(n)])
    m0 = metrics([pos[(-a[i]) % n] for i in range(n)])
    mG = metrics([pos[(1 - a[i]) % n] for i in range(n)])
    mQ = metrics([pos[(q_scalar - a[i]) % n] for i in range(n)])
    jc = joint_complexity({"T": mT, "I0": m0, "IG": mG, "IQ": mQ},
                          ["T", "I0", "IG", "IQ"])
    return mT["r"], m0["r"], mG["r"], mQ["r"], jc["R"]


# ---------------------------------------------------------------------------
# Planted simultaneous interval-exchange positive controls
# ---------------------------------------------------------------------------


def planted_interval_exchange_perm(n, r_target, rng):
    """Random r_target-block affine permutation of positions [0,n-1]
    (piecewise slope +/-1, arbitrary image-block order).  Used as the
    conjugating piecewise-affine permutation sigma."""
    if r_target < 2 or r_target > n:
        raise ValueError("need 2 <= r_target <= n")
    cuts = sorted(rng.sample(range(1, n), r_target - 1))
    bounds = [0] + cuts + [n]
    lengths = [bounds[i + 1] - bounds[i] for i in range(r_target)]
    cod_order = list(range(r_target))
    rng.shuffle(cod_order)
    cod_starts = [0] * r_target
    cur = 0
    for block_idx in cod_order:
        cod_starts[block_idx] = cur
        cur += lengths[block_idx]
    sig = [0] * n
    for i in range(r_target):
        a0 = bounds[i]
        L = lengths[i]
        cstart = cod_starts[i]
        eps = rng.choice([1, -1])
        for t in range(L):
            x = a0 + t
            y = cstart + (t if eps == 1 else L - 1 - t)
            sig[x] = y
    return sig


# ---------------------------------------------------------------------------
# Abstract dihedral ordering exhaustive search (small n diagnostic)
# ---------------------------------------------------------------------------


def abstract_stats(seq):
    n = len(seq)
    pos = pos_of(seq)
    piT = [pos[(seq[i] + 1) % n] for i in range(n)]
    pi0 = [pos[(-seq[i]) % n] for i in range(n)]
    piG = [pos[(1 - seq[i]) % n] for i in range(n)]
    return metrics(pi0)["r"], metrics(piG)["r"], metrics(piT)["r"]


def abstract_dihedral_search(n):
    affine = set()
    for u in range(1, n):
        for v in range(n):
            affine.add(tuple((u * i + v) % n for i in range(n)))
    best_max = 10 ** 9
    best_max_list = []
    best_pair = 10 ** 9
    best_pair_nonaff = 10 ** 9
    best_pair_nonaff_examples = []
    for seq in itertools.permutations(range(n)):
        s = abstract_stats(seq)
        mx = max(s)
        if mx < best_max:
            best_max = mx
            best_max_list = [(seq, s)]
        elif mx == best_max:
            best_max_list.append((seq, s))
        sp = s[0] + s[1]
        if sp < best_pair:
            best_pair = sp
        if seq not in affine:
            if sp < best_pair_nonaff:
                best_pair_nonaff = sp
                best_pair_nonaff_examples = [(seq, s)]
            elif sp == best_pair_nonaff and len(best_pair_nonaff_examples) < 5:
                best_pair_nonaff_examples.append((seq, s))
    n_aff_minmax = sum(1 for seq, s in best_max_list if seq in affine)
    return {
        "n": n,
        "min_max": best_max,
        "count_min_max": len(best_max_list),
        "affine_min_max": n_aff_minmax,
        "min_r0_plus_rG_all": best_pair,
        "min_r0_plus_rG_nonaff": best_pair_nonaff,
        "nonaff_examples": best_pair_nonaff_examples,
    }


def fmt_pairs_short(pairs, max_show=5):
    parts = []
    for (a, b, c, s) in pairs[:max_show]:
        lo = min(c, c + s * (b - a))
        hi = max(c, c + s * (b - a))
        parts.append(f"[{a},{b}]->[{lo},{hi}]({'+' if s == 1 else '-'})")
    if len(pairs) > max_show:
        parts.append(f"...(+{len(pairs)-max_show} more)")
    return "; ".join(parts)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main():
    t_start = time.perf_counter()
    out = []

    def P(s=""):
        out.append(s)
        print(s)

    P("=" * 100)
    P("SIMULTANEOUS INVOLUTION + TRANSLATION INTERVAL-PAIRING TOY STUDY")
    P("T_G(P)=P+G, I_0(P)=-P, I_G(P)=G-P, I_Q(P)=Q-P on T101/T211/T1009")
    P("=" * 100)
    P("Exact invoke target: cmd /c python interval_pairing_simultaneous_toy.py > "
      "interval_pairing_simultaneous_output.txt")
    P(f"Actual argv: {sys.argv}; cwd: {os.getcwd()}")
    P(f"Python: {sys.version.split()[0]} | platform: {platform.platform()}")
    P(f"SEED={SEED}; random_control_trials_per_type={RANDOM_CONTROL_TRIALS}; "
      f"generator_shifts={GENERATOR_SHIFTS}")
    P("Definitions:")
    P("  For a permutation pi of [0,n-1]: A=#{i: |pi(i+1)-pi(i)|=1},")
    P("  B(pi)={i in [0,n-2]: |pi(i+1)-pi(i)| != 1} (breakpoints),")
    P("  r(pi)=n-A=1+|B(pi)| = maximal monotone-run count = minimal number of")
    P("  affine interval pairs (slope +/-1).  Singleton runs are orientation 0;")
    P("  fixed points may lie inside an orientation -1 run or be singletons.")
    P("  Joint refinement: R_joint=1+|union_g B(g)| over g=T_G,I_0,I_G,I_Q;")
    P("  all four maps are affine (slope +/-1) on each of the R_joint intervals.")
    P("  overlap_excess=sum_g(r_g-1)-|union B_g| counts repeated breakpoints.")
    P("  Composition: T_G = I_G o I_0 as point maps, so r(T_G) <= r(I_0)+r(I_G)-1.")
    P("  Scalar orbit control is INADMISSIBLE: public Theta(n) orbit enumeration/")
    P("  table, which already solves the DLP lookup for Q.")
    P("  All full sorted point tables are DIAGNOSTIC ONLY.  No O(n^(1/3)) or")
    P("  ECDLP claim; AHT is a cited downstream oracle, not implemented here.")
    P()

    fixture_data = {}
    all_natural_rows = []
    all_sim_rows = []
    all_alt_rows = []

    for fidx, (name, p, a, b, n, G, Qfix) in enumerate(FIXTURES):
        pts, index = build_orbit(p, a, b, n, G)
        assert Qfix in index
        k_fix = index[Qfix]
        assert scalar_mul(k_fix, G, p, a) == Qfix
        assert scalar_mul(n, G, p, a) is None
        assert scalar_mul(2, G, p, a) == pts[2 % n]
        assert scalar_mul(5, G, p, a) == pts[5 % n]
        ext = find_external_offcurve_point(p, a, b)
        depth = (n - 1).bit_length()
        lparams = affine_line_params(p, depth)

        P("-" * 100)
        P(f"FIXTURE {name}: p={p}, a={a}, b={b}, n={n} (prime order), G={G}")
        P(f"  p,n primal; disc={(-16*(4*a**3+27*b**2))%p != 0}; #E(F_p)={n} "
          f"(Legendre count); fixture Q={Qfix}=[{k_fix}]G")
        P(f"  external off-curve point R0={ext}; recursive line depth={depth}; "
          f"n^(1/3)={n ** (1/3):.3f}")
        # Verify fixture target and shift points
        # Slope collision class diagnostics
        u, v = ext
        slope_counts = {}
        for j, Pt in enumerate(pts):
            if Pt is None or Pt[0] == u:
                continue
            s = (Pt[1] - v) * pow((Pt[0] - u) % p, -1, p) % p
            slope_counts[s] = slope_counts.get(s, 0) + 1
        colliding = sum(1 for c in slope_counts.values() if c >= 2)
        P(f"  slope_external finite tie diagnostics: {colliding} finite slope "
          f"classes with >=2 points (classes={len(slope_counts)}); finite ties "
          f"broken by (x,y)")
        P()

        # ---------------- Random controls ----------------
        rng_perm = random.Random(SEED + 11000 + 100 * (fidx + 1))
        rng_cyc = random.Random(SEED + 12000 + 100 * (fidx + 1))
        rng_inv = random.Random(SEED + 13000 + 100 * (fidx + 1))
        rng_dih = random.Random(SEED + 14000 + 100 * (fidx + 1))

        rand_perm_r = []
        rand_cyc_r = []
        rand_inv_r = []
        rand_dih = {"T": [], "I0": [], "IG": [], "IQ": [], "joint": []}
        for _ in range(RANDOM_CONTROL_TRIALS):
            pi = random_uniform_perm(n, rng_perm)
            rand_perm_r.append(metrics(pi)["r"])
            pi = random_n_cycle(n, rng_cyc)
            assert is_single_cycle(pi)
            rand_cyc_r.append(metrics(pi)["r"])
            pi = random_involution_one_fp(n, rng_inv)
            ok, nfp = is_involution_one_fp(pi)
            assert ok and nfp == 1
            rand_inv_r.append(metrics(pi)["r"])
            rt, r0, rg, rq, rj = random_dihedral_order_stats(n, k_fix, rng_dih)
            rand_dih["T"].append(rt)
            rand_dih["I0"].append(r0)
            rand_dih["IG"].append(rg)
            rand_dih["IQ"].append(rq)
            rand_dih["joint"].append(rj)

        pm, psd = mean_sd(rand_perm_r)
        cm, csd = mean_sd(rand_cyc_r)
        im, isd = mean_sd(rand_inv_r)
        dih_mean = {}
        dih_sd = {}
        for key in ("T", "I0", "IG", "IQ", "joint"):
            dih_mean[key], dih_sd[key] = mean_sd(rand_dih[key])
        exp_perm_r = n - 2 + 2.0 / n
        P(f"RANDOM CONTROLS ({RANDOM_CONTROL_TRIALS} seeded trials each; "
          f"random-order dihedral = random ordering of Z/n conjugated action):")
        P(f"  uniform random permutation   r: mean={pm:.3f} sd={psd:.3f} "
          f"range=[{min(rand_perm_r)},{max(rand_perm_r)}] theory E[r]={exp_perm_r:.3f}")
        P(f"  uniform random n-cycle       r: mean={cm:.3f} sd={csd:.3f} "
          f"range=[{min(rand_cyc_r)},{max(rand_cyc_r)}]")
        P(f"  random involution (1 fp)     r: mean={im:.3f} sd={isd:.3f} "
          f"range=[{min(rand_inv_r)},{max(rand_inv_r)}]")
        P(f"  random-order dihedral  r(T_G): mean={dih_mean['T']:.3f} "
          f"sd={dih_sd['T']:.3f} range=[{min(rand_dih['T'])},{max(rand_dih['T'])}]")
        P(f"                         r(I_0): mean={dih_mean['I0']:.3f} "
          f"sd={dih_sd['I0']:.3f} range=[{min(rand_dih['I0'])},{max(rand_dih['I0'])}]")
        P(f"                         r(I_G): mean={dih_mean['IG']:.3f} "
          f"sd={dih_sd['IG']:.3f} range=[{min(rand_dih['IG'])},{max(rand_dih['IG'])}]")
        P(f"                         r(I_Q): mean={dih_mean['IQ']:.3f} "
          f"sd={dih_sd['IQ']:.3f} range=[{min(rand_dih['IQ'])},{max(rand_dih['IQ'])}]")
        P(f"                         R_joint: mean={dih_mean['joint']:.3f} "
          f"sd={dih_sd['joint']:.3f} range=[{min(rand_dih['joint'])},{max(rand_dih['joint'])}]")
        P()

        # ---------------- Build all public orderings ----------------
        orders = {}
        build_ms = {}
        metas = {}
        for oname in NATURAL_ORDERS:
            t0 = time.perf_counter()
            order, meta = build_natural_order(oname, pts, p, a, b, n, ext,
                                             depth, lparams)
            build_ms[oname] = 1000.0 * (time.perf_counter() - t0)
            orders[oname] = order
            metas[oname] = meta
        for oname in SIM_ORDERS:
            t0 = time.perf_counter()
            order, meta = build_sim_order(oname, pts, p, a, b, n, G)
            build_ms[oname] = 1000.0 * (time.perf_counter() - t0)
            orders[oname] = order
            metas[oname] = meta
        t0 = time.perf_counter()
        orders[SCALAR_ORDER] = list(range(n))
        build_ms[SCALAR_ORDER] = 1000.0 * (time.perf_counter() - t0)
        metas[SCALAR_ORDER] = {"cells": n, "max_leaf": 1}
        t0 = time.perf_counter()
        orders[ALT_SLOPE_ORDER] = build_natural_order_alt_slope_yx(
            pts, p, a, b, n, ext)
        build_ms[ALT_SLOPE_ORDER] = 1000.0 * (time.perf_counter() - t0)
        metas[ALT_SLOPE_ORDER] = {"cells": None, "max_leaf": None}
        for oname, order in orders.items():
            assert sorted(order) == list(range(n)), (name, oname)

        # ---------------- Measure all orderings ----------------
        results = {}
        shift_rows = {}
        for oname in [SCALAR_ORDER] + ORDER_NAMES + [ALT_SLOPE_ORDER]:
            order = orders[oname]
            pos = pos_of(order)
            tick = time.perf_counter()
            # shift = 1 full simultaneous metrics
            mets = {}
            mets["T"] = metrics(scalar_pi(order, pos,
                                          lambda j: (j + 1) % n))
            mets["I0"] = metrics(scalar_pi(order, pos,
                                           lambda j: (-j) % n))
            mets["IG"] = metrics(scalar_pi(order, pos,
                                           lambda j: (1 - j) % n))
            mets["IQ"] = metrics(scalar_pi(order, pos,
                                           lambda j: (k_fix - j) % n))
            # Check exact algebraic identities
            assert is_single_cycle(scalar_pi(order, pos, lambda j: (j + 1) % n))
            ok0, fp0 = is_involution_one_fp(
                scalar_pi(order, pos, lambda j: (-j) % n))
            okG, fpG = is_involution_one_fp(
                scalar_pi(order, pos, lambda j: (1 - j) % n))
            okQ, fpQ = is_involution_one_fp(
                scalar_pi(order, pos, lambda j: (k_fix - j) % n))
            assert ok0 and fp0 == 1 and okG and fpG == 1 and okQ and fpQ == 1
            piT = scalar_pi(order, pos, lambda j: (j + 1) % n)
            pi0 = scalar_pi(order, pos, lambda j: (-j) % n)
            piG = scalar_pi(order, pos, lambda j: (1 - j) % n)
            for i in range(n):
                assert piT[i] == piG[pi0[i]], (oname, "T=IG o I0")
                assert piG[i] == piT[pi0[i]], (oname, "IG=T o I0")
                assert pi0[pi0[i]] == i
                assert piG[piG[i]] == i
            rT = mets["T"]["r"]
            r0 = mets["I0"]["r"]
            rG = mets["IG"]["r"]
            rQ = mets["IQ"]["r"]
            assert rT <= r0 + rG - 1
            jc3 = joint_complexity(mets, ["T", "I0", "IG"])
            jc4 = joint_complexity(mets, ["T", "I0", "IG", "IQ"])
            # Folded identities
            if rG == 1:
                assert rT == r0 and mets["T"]["bp"] == mets["I0"]["bp"]
            if r0 == 1:
                assert rT == rG
                assert mets["IG"]["bp"] == {n - 2 - i for i in mets["T"]["bp"]}
            # shift controls d=2,5: T_{dG}, I_{dG}
            shifts = {}
            for d in GENERATOR_SHIFTS:
                piTd = scalar_pi(order, pos, lambda j, d=d: (j + d) % n)
                assert is_single_cycle(piTd)
                piId = scalar_pi(order, pos, lambda j, d=d: (d - j) % n)
                okd, fpd = is_involution_one_fp(piId)
                assert okd and fpd == 1
                mTd = metrics(piTd)
                mId = metrics(piId)
                for i in range(n):
                    assert piTd[i] == piId[pi0[i]]
                assert mTd["r"] <= r0 + mId["r"] - 1
                shifts[d] = (mTd["r"], mId["r"])
            measure_ms = 1000.0 * (time.perf_counter() - tick)
            zT = (rT - dih_mean["T"]) / dih_sd["T"] if dih_sd["T"] > 0 else 0.0
            z0 = (r0 - dih_mean["I0"]) / dih_sd["I0"] if dih_sd["I0"] > 0 else 0.0
            zG = (rG - dih_mean["IG"]) / dih_sd["IG"] if dih_sd["IG"] > 0 else 0.0
            results[oname] = {
                "mets": mets, "jc": jc4, "jc3": jc3, "shifts": shifts,
                "zT": zT, "z0": z0, "zG": zG,
                "slack": r0 + rG - 1 - rT,
                "measure_ms": measure_ms,
            }
            shift_rows[oname] = shifts
            row = {
                "fixture": name, "n": n, "ordering": oname,
                "rT": rT, "r0": r0, "rG": rG, "rQ": rQ,
                "R": jc4["R"], "R3": jc3["R"], "sum_r": jc4["sum_r"],
                "excess": jc4["overlap_excess"],
                "sh_T0": jc4["shared"]["T&I0"],
                "sh_TG": jc4["shared"]["T&IG"],
                "sh_0G": jc4["shared"]["I0&IG"],
                "zT": zT, "z0": z0, "zG": zG,
                "shift2": shifts[2], "shift5": shifts[5],
                "build_ms": build_ms[oname],
            }
            if oname in NATURAL_ORDERS:
                all_natural_rows.append(row)
            elif oname in SIM_ORDERS:
                all_sim_rows.append(row)
            elif oname == ALT_SLOPE_ORDER:
                all_alt_rows.append(row)

        # ---------------- Print full tables (shift=G) ----------------
        hdr = (f"{'ordering':30s} {'rT':>5s} {'rI0':>5s} {'rIG':>5s} {'rIQ':>5s} "
               f"{'R3':>5s} {'R4':>5s} {'R4/n':>6s} {'sum_r':>5s} {'ovlp':>4s} "
               f"{'T&I0':>5s} {'T&IG':>5s} {'0&G':>5s} {'slck':>4s} "
               f"{'zT':>6s} {'zI0':>6s} {'zIG':>6s}")

        def print_table_row(oname):
            rw = results[oname]
            m = rw["mets"]
            jc = rw["jc"]
            jc3 = rw["jc3"]
            P(f"{oname:30s} {m['T']['r']:5d} {m['I0']['r']:5d} "
              f"{m['IG']['r']:5d} {m['IQ']['r']:5d} {jc3['R']:5d} "
              f"{jc['R']:5d} {jc['R']/n:6.4f} {jc['sum_r']:5d} "
              f"{jc['overlap_excess']:4d} "
              f"{jc['shared']['T&I0']:5d} {jc['shared']['T&IG']:5d} "
              f"{jc['shared']['I0&IG']:5d} {rw['slack']:4d} "
              f"{rw['zT']:6.2f} {rw['z0']:6.2f} {rw['zG']:6.2f}")

        P(f"[{name}] FULL TABLE shift=G (diagnostic only; z vs random-order "
          f"dihedral control).")
        P("  R3=1+|B(T_G) u B(I_0) u B(I_G)| (dihedral generators); "
          f"R4=1+|B(T_G) u B(I_0) u B(I_G) u B(I_Q)|;")
        P("  sum_r=rT+rI0+rIG+rIQ (total individual pairs); ovlp=sum_r-4-(R4-1) "
          "overlapping breakpoint excess;")
        P("  slck=rI0+rIG-1-rT (composition-bound slack, >=0).")
        P("NATURAL/PUBLIC ORDERINGS:")
        P(hdr)
        for oname in NATURAL_ORDERS:
            print_table_row(oname)
        P()
        P(f"[{name}] SIMULTANEOUS INVOLUTION ORDERINGS (public, involution-aware; "
          f"diagnostic only):")
        P(hdr)
        for oname in SIM_ORDERS:
            print_table_row(oname)
        P()
        P(f"[{name}] NATURAL SLOPE TIE-BREAK SIBLING (diagnostic; finite "
          f"equal-slope ties by (y,x) instead of (x,y)):")
        P(hdr)
        print_table_row(ALT_SLOPE_ORDER)
        P(f"  x=0 affine points V={sum(1 for Pt in pts if Pt is not None and Pt[0] == 0)}; "
          f"exact I_0 run structure explained in option doc "
          f"(r(I_0)={'2' if sum(1 for Pt in pts if Pt is not None and Pt[0] == 0) == 0 else '3'}; "
          f"T_G/I_G/I_Q stay near n).")
        P()
        rw = results[SCALAR_ORDER]
        m = rw["mets"]
        jc = rw["jc"]
        jc3 = rw["jc3"]
        P("INADMISSIBLE POSITIVE CONTROL (scalar orbit order; public Theta(n) "
          "orbit enumeration/table already solves the DLP lookup for Q):")
        P(f"  {SCALAR_ORDER:28s} rT={m['T']['r']} rI0={m['I0']['r']} "
          f"rIG={m['IG']['r']} rIQ={m['IQ']['r']} R3={jc3['R']} "
          f"R4={jc['R']} sum_r={jc['sum_r']} ovlp={jc['overlap_excess']} "
          f"shared(T,I0)={jc['shared']['T&I0']} shared(T,IG)={jc['shared']['T&IG']} "
          f"shared(I0,IG)={jc['shared']['I0&IG']} slack={rw['slack']}")
        P("  scalar pairings for T_G (r=2): " +
          fmt_pairs_short(pairings_from_runs(
              scalar_pi(orders[SCALAR_ORDER], pos_of(orders[SCALAR_ORDER]),
                        lambda j: (j + 1) % n))))
        P()

        # ---------------- Shift controls table ----------------
        P(f"[{name}] GENERATOR-SHIFT CONTROLS: G'=dG for d=2,5; I_{{dG}}(P)=dG-P")
        P(f"{'ordering':30s} {'rT(G)':>5s} {'rT(2G)':>6s} {'rT(5G)':>6s} "
          f"{'rI0':>5s} {'rIG(G)':>6s} {'rI(2G)':>6s} {'rI(5G)':>6s} {'rIQ':>5s}")
        for oname in [SCALAR_ORDER] + ORDER_NAMES + [ALT_SLOPE_ORDER]:
            rw = results[oname]
            m = rw["mets"]
            sh = rw["shifts"]
            P(f"{oname:30s} {m['T']['r']:5d} {sh[2][0]:6d} {sh[5][0]:6d} "
              f"{m['I0']['r']:5d} {m['IG']['r']:6d} {sh[2][1]:6d} "
              f"{sh[5][1]:6d} {m['IQ']['r']:5d}")
        P()

        # ---------------- Tie-break sensitivity & reversal control ----------------
        alt_m = results[ALT_SLOPE_ORDER]["mets"]
        prim_m = results["slope_external_offcurve"]["mets"]
        P(f"[{name}] TIE-BREAK SENSITIVITY (diagnostic): slope_external_offcurve "
          f"with finite equal-slope ties by (y,x) instead of (x,y):")
        P(f"  alt(y,x): rT={alt_m['T']['r']} rI0={alt_m['I0']['r']} "
          f"rIG={alt_m['IG']['r']} rIQ={alt_m['IQ']['r']} "
          f"R3={results[ALT_SLOPE_ORDER]['jc3']['R']} "
          f"R4={results[ALT_SLOPE_ORDER]['jc']['R']}")
        P(f"  primary(x,y): rT={prim_m['T']['r']} rI0={prim_m['I0']['r']} "
          f"rIG={prim_m['IG']['r']} rIQ={prim_m['IQ']['r']}")
        # Exact reversal control: reversing any ordering leaves all run counts
        # and R_joint invariant (conjugation by full reversal preserves adjacency).
        for oname in ("lex_affine_xy", "slope_external_offcurve",
                      "sim_fold_IG_xmin", "sim_fold_neg_x"):
            rev = list(reversed(orders[oname]))
            posr = pos_of(rev)
            vals = (
                metrics(scalar_pi(rev, posr, lambda j: (j + 1) % n))["r"],
                metrics(scalar_pi(rev, posr, lambda j: (-j) % n))["r"],
                metrics(scalar_pi(rev, posr, lambda j: (1 - j) % n))["r"],
                metrics(scalar_pi(rev, posr, lambda j: (k_fix - j) % n))["r"],
            )
            orig = results[oname]["mets"]
            assert vals == (orig["T"]["r"], orig["I0"]["r"],
                            orig["IG"]["r"], orig["IQ"]["r"])
        P("  reversal control: reversed order gives identical (rT,rI0,rIG,rIQ) "
          "for checked natural/folded orders (exact adjacency invariance).")
        P()

        # ---------------- Correctly labelled timing diagnostics ----------------
        P(f"[{name}] WALL-CLOCK TIMING (diagnostic only; counts deterministic; "
          f"build/sort includes key evaluation + full sort):")
        P(f"  {'ordering':32s} {'diag_build_sort_ms':>20s} {'measure_all_shifts_ms':>22s}")
        for oname in [SCALAR_ORDER] + ORDER_NAMES + [ALT_SLOPE_ORDER]:
            P(f"  {oname:32s} {build_ms[oname]:20.3f} "
              f"{results[oname]['measure_ms']:22.3f}")
        P()

        # ---------------- Deletion endpoint + split-bound validation ----------------
        # Correct endpoint-qualified component check k in {1, k_fix, n-1} on
        # scalar order and lex_affine_xy; exact BFS is a small-n validation.
        P(f"[{name}] TWO-EDGE DELETION / COMPONENT CHECK (endpoint-qualified "
          f"k=1,k_fix,n-1; exact BFS diagnostic):")
        P(f"  {'ordering':20s} {'k':>5s} {'pairs_before':>12s} {'pairs_after':>11s} "
          f"{'size(Q)':>7s} {'size(O)':>7s} {'pass':>5s}")
        for oname in (SCALAR_ORDER, "lex_affine_xy"):
            order = orders[oname]
            pos = pos_of(order)
            piT = scalar_pi(order, pos, lambda j: (j + 1) % n)
            pairs = pairings_from_runs(piT)
            verify_pairings(pairs, piT)
            for kchk in (1, k_fix, n - 1):
                o_idx = pos[0]
                q_idx = pos[kchk]
                mod = delete_domain_edge(pairs, o_idx, piT)
                mod = delete_domain_edge(mod, q_idx, piT)
                sQ = component_size_from_pairs(mod, n, q_idx)
                sO = component_size_from_pairs(mod, n, o_idx)
                ok = (sQ == kchk and sO == n - kchk)
                assert ok
                P(f"  {oname:20s} {kchk:5d} {len(pairs):12d} {len(mod):11d} "
                  f"{sQ:7d} {sO:7d} {'PASS' if ok else 'FAIL':>5s}")
        P()

        fixture_data[name] = {
            "n": n, "p": p, "a": a, "b": b, "k_fix": k_fix,
            "dih_mean": dih_mean, "dih_sd": dih_sd,
            "results": results,
        }

    # ---------------- Planted simultaneous interval-exchange controls ----------------
    P("=" * 100)
    P("PLANTED SIMULTANEOUS INTERVAL-EXCHANGE POSITIVE CONTROLS (n=107, T101 size)")
    P("=" * 100)
    P("Construction: choose a seeded random r_target-block affine permutation")
    P("sigma of [0,n-1] (piecewise slope +/-1, arbitrary image-block order) and")
    P("conjugate the standard dihedral action on Z/n: T:j->j+1, I_0:j->-j,")
    P("I_G:j->1-j, I_Q:j->q-j (q=37).  Induced position permutation pi_M =")
    P("sigma^{-1} o M o sigma.  Since r(sigma)<=r_target, r(sigma^{-1})<=r_target")
    P("and r(M)=2, composition gives r(pi_M) <= 2*r_target (actual bound uses")
    P("measured r(sigma)); pi_T is always a single n-cycle.  Ordering is")
    P("arbitrary/inadmissible (uses scalar labels); positive control only.")
    n_plant = 107
    q_plant = 37
    P(f"{'r_tgt':>5s} {'attmpt':>7s} {'r_sig':>5s} {'rT':>5s} {'rI0':>5s} "
      f"{'rIG':>5s} {'rIQ':>5s} {'R3':>5s} {'R4':>5s} {'sum_r':>5s} "
      f"{'bound2s':>7s} {'all<=bnd':>8s}")
    for r_target in [2, 3, 4, 5, 6, 8, 12, 16]:
        rng_p = random.Random(SEED + 30000 + 97 * r_target)
        attempts = 0
        while True:
            attempts += 1
            sig = planted_interval_exchange_perm(n_plant, r_target, rng_p)
            assert is_permutation(sig)
            r_sig = metrics(sig)["r"]
            if r_sig == r_target:
                break
            if attempts > 5000:
                raise RuntimeError(f"no exact planted sigma for r={r_target}")
        pos = pos_of(sig)
        piT = [pos[(sig[i] + 1) % n_plant] for i in range(n_plant)]
        assert is_single_cycle(piT)
        mT = metrics(piT)
        m0 = metrics([pos[(-sig[i]) % n_plant] for i in range(n_plant)])
        mG = metrics([pos[(1 - sig[i]) % n_plant] for i in range(n_plant)])
        mQ = metrics([pos[(q_plant - sig[i]) % n_plant] for i in range(n_plant)])
        jc3 = joint_complexity({"T": mT, "I0": m0, "IG": mG},
                               ["T", "I0", "IG"])
        jc = joint_complexity({"T": mT, "I0": m0, "IG": mG, "IQ": mQ},
                              ["T", "I0", "IG", "IQ"])
        bnd = 2 * r_sig
        all_ok = all(m["r"] <= bnd for m in (mT, m0, mG, mQ))
        assert all_ok
        P(f"{r_target:5d} {attempts:7d} {r_sig:5d} {mT['r']:5d} {m0['r']:5d} "
          f"{mG['r']:5d} {mQ['r']:5d} {jc3['R']:5d} {jc['R']:5d} "
          f"{jc['sum_r']:5d} {bnd:7d} {str(all_ok):>8s}")
    P()

    # ---------------- Abstract dihedral exhaustive search n=5,7 ----------------
    P("=" * 100)
    P("ABSTRACT DIHEDRAL ORDERING EXHAUSTIVE SEARCH (n=5,7; diagnostic only)")
    P("=" * 100)
    P("All orderings of Z/n; T:j->j+1, I_0:j->-j, I_G:j->1-j.  Affine =")
    P("sequences a_i=(u*i+v) mod n, u!=0 (the scalar/cyclic orderings).")
    for n_abs in (5, 7):
        res_abs = abstract_dihedral_search(n_abs)
        ex = res_abs["nonaff_examples"][0]
        P(f"n={n_abs}: min over all orderings of max(rI0,rIG,rT)="
          f"{res_abs['min_max']}; minimizers={res_abs['count_min_max']}, "
          f"of which affine={res_abs['affine_min_max']}; "
          f"min rI0+rIG all={res_abs['min_r0_plus_rG_all']}, "
          f"non-affine={res_abs['min_r0_plus_rG_nonaff']}; "
          f"non-affine example seq={ex[0]} (rI0,rIG,rT)={ex[1]}")
    P("Interpretation (small-n only, not a theorem for general n): achieving")
    P("r<=2 for all three maps is equivalent to the cyclic/scalar ordering at")
    P("n=5,7; non-affine folded orderings can achieve (3,1,3)/(1,3,3) but not")
    P("(2,2,2).  The public coordinate-key orderings tested here do not find")
    P("such bounded simultaneous complexity; scalar order requires Theta(n)")
    P("orbit enumeration/table and is inadmissible.")
    P()

    # ---------------- r+2 split-bound control (both cuts interior) ----------------
    P("=" * 100)
    P("R+2 SPLIT-BOUND CONTROL (planted single-cycle permutation n=15, r=5; both cuts interior)")
    P("=" * 100)
    n_r2 = 15
    r2_target = 5
    rng_r2 = random.Random(SEED + 77001)
    r2_found = None
    for attempt in range(1, 5001):
        pi_r2 = planted_interval_exchange_perm(n_r2, r2_target, rng_r2)
        if not is_single_cycle(pi_r2):
            continue
        m_r2 = metrics(pi_r2)
        if m_r2["r"] != r2_target:
            continue
        pairs_r2 = pairings_from_runs(pi_r2)
        interior = []
        for aa, bb, oo in m_r2["runs"]:
            if bb - aa >= 2:
                interior.extend(range(aa + 1, bb))
        for za in interior:
            for zb in interior:
                if za == zb:
                    continue
                mod = delete_domain_edge(pairs_r2, za, pi_r2)
                mod2 = delete_domain_edge(mod, zb, pi_r2)
                if len(mod2) != r2_target + 2:
                    continue
                x = za
                kstep = 0
                while x != zb:
                    x = pi_r2[x]
                    kstep += 1
                if not (0 < kstep < n_r2):
                    continue
                sQ = component_size_from_pairs(mod2, n_r2, zb)
                sO = component_size_from_pairs(mod2, n_r2, za)
                if sQ == kstep and sO == n_r2 - kstep:
                    r2_found = (attempt, pi_r2, m_r2, pairs_r2, za, zb,
                                kstep, mod2, sQ, sO)
                    break
            if r2_found:
                break
        if r2_found:
            break
    assert r2_found is not None
    attempt, pi_r2, m_r2, pairs_r2, za, zb, kstep, mod2, sQ, sO = r2_found
    P(f"n={n_r2}, r={m_r2['r']}, planted attempt={attempt}; "
      f"pi={pi_r2}")
    P(f"pairs_before={len(pairs_r2)}: {fmt_pairs_short(pairs_r2, max_show=10)}")
    P(f"cut source vertices O_v={za}, Q_v={zb} (both strictly interior to "
      f"non-singleton runs); forward step k={kstep}; pairs_after={len(mod2)}="
      f"r+2={r2_target+2}; BFS size(Q)={sQ}, size(O)={sO} PASS")
    P("  (Exact BFS expansion is small-n validation only; not AHT.)")
    P()

    # ---------------- Summary across fixtures ----------------
    P("=" * 100)
    P("SUMMARY ACROSS FIXTURES (diagnostic-only full tables; natural vs sim)")
    P("=" * 100)

    def summarize(rows, label):
        if not rows:
            return
        frac_T = [r["rT"] / r["n"] for r in rows]
        frac_0 = [r["r0"] / r["n"] for r in rows]
        frac_G = [r["rG"] / r["n"] for r in rows]
        frac_Q = [r["rQ"] / r["n"] for r in rows]
        frac_R = [r["R"] / r["n"] for r in rows]
        frac_R3 = [r["R3"] / r["n"] for r in rows]
        maxz_T = max(abs(r["zT"]) for r in rows)
        maxz_G = max(abs(r["zG"]) for r in rows)
        maxz_0 = max(abs(r["z0"]) for r in rows)
        P(f"{label}: rows={len(rows)}")
        P(f"  rT/n range=[{min(frac_T):.4f},{max(frac_T):.4f}] mean={sum(frac_T)/len(frac_T):.4f}")
        P(f"  rI0/n range=[{min(frac_0):.4f},{max(frac_0):.4f}] mean={sum(frac_0)/len(frac_0):.4f}")
        P(f"  rIG/n range=[{min(frac_G):.4f},{max(frac_G):.4f}] mean={sum(frac_G)/len(frac_G):.4f}")
        P(f"  rIQ/n range=[{min(frac_Q):.4f},{max(frac_Q):.4f}] mean={sum(frac_Q)/len(frac_Q):.4f}")
        P(f"  R4_joint/n range=[{min(frac_R):.4f},{max(frac_R):.4f}] mean={sum(frac_R)/len(frac_R):.4f}")
        P(f"  R3_joint/n range=[{min(frac_R3):.4f},{max(frac_R3):.4f}] mean={sum(frac_R3)/len(frac_R3):.4f}")
        P(f"  min_r T/I0/IG/IQ over rows: "
          f"T={min(r['rT'] for r in rows)}, I0={min(r['r0'] for r in rows)}, "
          f"IG={min(r['rG'] for r in rows)}, IQ={min(r['rQ'] for r in rows)}, "
          f"R3={min(r['R3'] for r in rows)}, R4={min(r['R'] for r in rows)}")
        P(f"  max |z| vs random-order dihedral: T={maxz_T:.2f}, I0={maxz_0:.2f}, IG={maxz_G:.2f}")

    summarize(all_natural_rows, "NATURAL/PUBLIC ORDERINGS (7 orderings x 3 fixtures)")
    summarize(all_sim_rows, "SIMULTANEOUS INVOLUTION PUBLIC ORDERINGS (12 x 3)")
    summarize(all_alt_rows, "ALT SLOPE TIE-BREAK SIBLING (1 x 3; natural diagnostic)")

    # Additional diagnostics: exact alt-slope structure and fold minima
    P()
    P("KEY DIAGNOSTIC FACTS:")
    P("* No tested natural/public ordering gives sublinear r(T_G): natural")
    P("  rT/n in [0.9813,1.0000], rIG/n in [0.9626,1.0000]; involution-aware")
    P("  public rows lower rT only to rT/n >= 0.8037 (still linear), and rIQ/n")
    P("  >= 0.9207 in every public row.  Joint complexity stays linear too:")
    P("  natural rows have R3/n >= 0.9990, R4/n=1.0000; across all public rows")
    P("  R3/n >= 0.8037 and R4/n >= 0.9824.")
    P("* Individual involutions CAN be made O(1) by public orderings:")
    P("  (a) a fold construction makes either I_0 or I_G exactly the full")
    P("      reversal i->n-1-i with r=1 (one affine pair, orientation -1);")
    P("  (b) the natural sibling slope_external_offcurve_yx_tie makes I_0 have")
    P("      r=2 (if no x=0 affine points: V=0, e.g. T211) or r=3 (if V>0,")
    P("      e.g. T101/T1009 V=2: nonvertical reversal, vertical reversal,")
    P("      singleton O); yet T_G and I_G stay near n and R3,R4 stay near n.")
    P("  These are single-involution compressions, not simultaneous compression.")
    P("* Folded identities: if r(I_G)=1 then T_G=I_G o I_0 has r(T_G)=r(I_0)")
    P("  and B(T_G)=B(I_0) (R reversal cancels in differences); if r(I_0)=1")
    P("  then r(T_G)=r(I_G) and B(I_G) is the reversal-reflection of B(T_G).")
    P("  Hence folded orders share all of the smaller breakpoint set (T&I0 or")
    P("  T&IG printed = r_other-1) but the surviving linear count is still")
    P("  >=0.8037n; R3=r_other, R4 usually ~n because I_Q is not folded.")
    P("* Exact composition bound r(T_G)<=r(I_0)+r(I_G)-1 holds with equality")
    P("  for all folded rows and strict slack for natural rows; scalar control")
    P("  has r=(2,2,2,2), R3=4, R4=5 (breakpoints of the four maps differ;")
    P("  R_joint is not simply max_g r_g).")
    P("* Random-order dihedral controls (random ordering of Z/n conjugated")
    P("  action) match r_T/r_IG near n and give R4=n in all 40 trials; r_I0")
    P("  is linear in primary natural orderings but the alt-slope tie gives a")
    P("  public order making one involution O(1).")
    P("* Planted simultaneous interval exchanges via conjugation by an exact")
    P("  r_sig-block affine permutation give all r<=2*r_sig and joint R3/R4")
    P("  growing with r_sig, validating the simultaneous measurement/controls.")
    P("* r=Theta(n) is an empirical finite-toy statement (observed near-n")
    P("  scaling on three sizes); no general asymptotic proof is claimed.")
    P()
    P()
    P("COST ACCOUNTING / RANK-SELECT STATUS:")
    P("* baseline natural/public orderings (lex affine xy/yx, lex projective")
    P("  xyz/zyx, Morton xy, slope_external primary/alt, recursive affine")
    P("  lines): key evaluation costs O(1) coordinate comparisons, O(log p)")
    P("  bit ops (Morton), or O(1) field ops incl. one inversion (slope), or")
    P("  O(log n) field ops (recursive lines); full diagnostic sort O(n log n)")
    P("  time, O(n) memory; no admissible exact polylog rank/select supplied;")
    P("  full sorted point table is diagnostic only.")
    P("* involution-aware public orderings (sim_*): key evaluation requires")
    P("  O(1) group/field ops per point (compute G-P or -P and symmetric pair")
    P("  key; fold fixed point F=[(n+1)/2]G costs O(log n) group ops once);")
    P("  full diagnostic sort O(n log n) time, O(n) memory; no admissible exact")
    P("  polylog rank/select supplied.")
    P("* scalar_orbit_control: INADMISSIBLE; public Theta(n) orbit enumeration/")
    P("  table (which already gives rank(Q)=k, a DLP lookup).")
    P()
    P("STOPPING RULE / SCOPE:")
    P("Criteria 1-3 of Priority 3 triggered: observed near-n r and random-")
    P("control scaling; no admissible sublinear/polylog rank/select supplied for")
    P("the tested orderings; constructing a pairing description from a natural")
    P("ordering would require the full sorted point table / O(n) orbit data.")
    P("Criterion 4 (no method for recovering marked component weight) is NOT")
    P("triggered: weighted AHT / orbit-label variant supplies component weights")
    P("(cited oracle; not executed here).  No O(n^(1/3)) or ECDLP claim.")
    P()
    elapsed = time.perf_counter() - t_start
    P(f"Wall-clock runtime (inside script, excludes redirection): {elapsed:.3f} s")
    P("Counts deterministic (seeded RNG); timing columns/invoke header are")
    P("wall-clock diagnostic; captured output should be UTF-8/ASCII without BOM.")
    P("=" * 100)
    return out


if __name__ == "__main__":
    main()
