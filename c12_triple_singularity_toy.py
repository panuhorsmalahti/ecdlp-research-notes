#!/usr/bin/env python3
"""
C12 direction 01 -- exact toy: detect a cross-colour triple point by the
excess length of the saturated Jacobian scheme of a line arrangement.

Deterministic, stdlib-only.  Small ordinary prime-field curves; b = 4, 6, 8.
The script:
  * verifies local Jacobian quotients over Q and over F_p (1 vs 4 vs 9);
  * builds planted-cross, planted-monochrome, generic, zero-target-coefficient,
    duplicate-point and off-cubic fourfold controls;
  * computes exact saturated local lengths / quotient dimensions for all seven
    nonempty colour subsets and their inclusion-exclusion E;
  * checks incidence, six-term relation recovery, verification and discards;
  * measures pair formation, dualisation, incidence/localisation, direct
    baseline and dense degree-D product expansion (the stop-rule object);
  * reports exact cost/memory counts and the r^{1/6} asymptotic accounting.

No O(n^{1/3}) / practical ECDLP claim is made.
"""

import math
import random
import sys
import time
from fractions import Fraction

START_TIME = time.perf_counter()

# ---------------------------------------------------------------------------
# Basic number theory / finite fields
# ---------------------------------------------------------------------------

def is_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d = n - 1
    s = 0
    while d % 2 == 0:
        s += 1
        d //= 2
    for a in (2, 3, 5, 7, 11, 13, 17):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def factor_small(n):
    fs = []
    d = 2
    while d * d <= n:
        while n % d == 0:
            fs.append(d)
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        fs.append(n)
    return fs


def point_count(p, a, b):
    """Naive exact #E(F_p) for y^2 = x^3 + a x + b, p small."""
    total = p + 1
    for x in range(p):
        rhs = (x * x % p * x + a * x + b) % p
        if rhs:
            leg = pow(rhs, (p - 1) // 2, p)
            total += -1 if leg == p - 1 else 1
    return total


class Curve:
    """Affine short Weierstrass curve; point at infinity is None."""

    def __init__(self, p, a, b, r):
        self.p = p
        self.a = a
        self.b = b
        self.r = r

    def on_curve(self, P):
        if P is None:
            return True
        x, y = P
        p = self.p
        return (y * y - (x * x % p * x + self.a * x + self.b)) % p == 0

    def neg(self, P):
        if P is None:
            return None
        return (P[0], (-P[1]) % self.p)

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        p = self.p
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            m = ((3 * x1 * x1 + self.a) % p) * pow((2 * y1) % p, p - 2, p) % p
        else:
            m = ((y2 - y1) % p) * pow((x2 - x1) % p, p - 2, p) % p
        x3 = (m * m - x1 - x2) % p
        y3 = (m * (x1 - x3) - y1) % p
        return (x3, y3)

    def mul(self, k, P):
        if P is None or k == 0:
            return None
        if k < 0:
            k = -k
            P = self.neg(P)
        R = None
        B = P
        while k:
            if k & 1:
                R = self.add(R, B)
            B = self.add(B, B)
            k >>= 1
        return R

    def random_point(self, rng):
        p = self.p
        while True:
            x = rng.randrange(p)
            rhs = (x * x % p * x + self.a * x + self.b) % p
            if rhs == 0:
                # For an odd prime-order group there is no non-trivial
                # 2-torsion point, so this should not happen; skip if it does.
                continue
            leg = pow(rhs, (p - 1) // 2, p)
            if leg == 1:
                y = pow(rhs, (p + 1) // 4, p)  # p == 3 mod 4 for our curve
                if (y * y) % p != rhs:
                    y = (-y) % p
                return (x, y)


# ---------------------------------------------------------------------------
# Local Jacobian quotient dimension (exact graded linear algebra)
# ---------------------------------------------------------------------------

def rank_mod_p(rows, ncols, p):
    """Exact rank over F_p by Gaussian elimination (rows are short)."""
    A = [r[:] for r in rows if any((x % p) for x in r)]
    if not A:
        return 0
    rank = 0
    for c in range(ncols):
        piv = None
        for i in range(rank, len(A)):
            if A[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        prow = [(x % p) for x in A[rank]]
        inv = pow(prow[c], p - 2, p)
        prow = [(x * inv) % p for x in prow]
        A[rank] = prow
        for i in range(rank + 1, len(A)):
            val = A[i][c] % p
            if val:
                ri = A[i]
                for k in range(c, ncols):
                    ri[k] = (ri[k] - val * prow[k]) % p
        rank += 1
        if rank == len(A):
            break
    return rank


def rank_fraction(rows):
    A = [[Fraction(x) for x in r] for r in rows if any(x != 0 for x in r)]
    if not A:
        return 0
    ncols = len(A[0])
    rank = 0
    for c in range(ncols):
        piv = None
        for i in range(rank, len(A)):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        prow = A[rank]
        inv = Fraction(1, 1) / prow[c]
        prow = [x * inv for x in prow]
        A[rank] = prow
        for i in range(rank + 1, len(A)):
            val = A[i][c]
            if val != 0:
                ri = A[i]
                for k in range(c, ncols):
                    ri[k] = ri[k] - val * prow[k]
        rank += 1
        if rank == len(A):
            break
    return rank


def _local_ideal_hilbert(forms, rank_fn, zero):
    """
    forms = distinct linear forms (alpha, beta) through the origin.
    F = product(forms), homogeneous of degree m.  We compute the Hilbert
    function of R/(F_u, F_v, F) degree by degree and stop at the first zero
    degree component.  For an ordinary m-fold point this should give
    (1+t+...+t^{m-2})^2 and dimension (m-1)^2.
    """
    m = len(forms)
    if m < 2:
        return 0, []
    # F coefficients: poly[i] = coeff of u^i v^(m-i)
    poly = [zero + 1]
    degree = 0
    for alpha, beta in forms:
        new = [zero] * (degree + 2)
        for i in range(degree + 1):
            v = poly[i]
            new[i] = new[i] + beta * v          # v * u^i v^(d-i)
            new[i + 1] = new[i + 1] + alpha * v  # u * u^i v^(d-i)
        poly = new
        degree += 1
    # partial derivatives, degree m-1
    Fu = [zero] * m
    Fv = [zero] * m
    for j in range(m):
        Fu[j] = (j + 1) * poly[j + 1]
        Fv[j] = (m - j) * poly[j]
    generators = [(m - 1, Fu), (m - 1, Fv), (m, poly)]
    hilbert = []
    dim = 0
    d = 0
    max_d = 2 * m + 4
    while True:
        if d > max_d:
            raise RuntimeError("local Hilbert computation did not terminate")
        rows = []
        for gdeg, gcoef in generators:
            if d < gdeg:
                continue
            k = d - gdeg
            # multiply generator by all monomials u^a v^(k-a), a=0..k
            for a in range(k + 1):
                row = [zero] * (d + 1)
                for i, coef in enumerate(gcoef):
                    if coef != zero:
                        row[i + a] = row[i + a] + coef
                rows.append(row)
        rk = rank_fn(rows, d + 1)
        h = (d + 1) - rk
        hilbert.append(h)
        dim += h
        if h == 0:
            break
        d += 1
    return dim, hilbert


def normalized_slope(form, p):
    alpha, beta = form[0] % p, form[1] % p
    if alpha:
        return (1, (beta * pow(alpha, p - 2, p)) % p)
    return (0, 1)


def local_quotient_dim(forms, p):
    """
    Exact dim k[[u,v]]/(F, F_u, F_v) for the product of homogeneous linear
    forms through the origin, over F_p.  Returns (None, []) for coincident
    line factors (non-isolated singular locus).
    """
    m = len(forms)
    if m < 2:
        return 0, []
    slopes = [normalized_slope(f, p) for f in forms]
    if len(set(slopes)) != m:
        return None, []
    forms_mod = [(f[0] % p, f[1] % p) for f in forms]
    dim, hilbert = _local_ideal_hilbert(
        forms_mod, lambda rows, nc: rank_mod_p(rows, nc, p), zero=0
    )
    return dim, hilbert


def local_quotient_dim_rational(forms):
    slopes = []
    for alpha, beta in forms:
        if alpha != 0:
            slopes.append((Fraction(1, 1), Fraction(beta, alpha)))
        else:
            slopes.append((Fraction(0, 1), Fraction(1, 1)))
    if len(set(slopes)) != len(forms):
        return None, []
    return _local_ideal_hilbert(
        [(Fraction(a), Fraction(b)) for a, b in forms],
        lambda rows, nc: rank_fraction(rows),
        zero=Fraction(0, 1),
    )


# ---------------------------------------------------------------------------
# Projective line arrangement utilities
# ---------------------------------------------------------------------------

def dual_line(P):
    """Dual of an affine point (x,y) on the plane cubic: line x U + y V + W."""
    return (P[0], P[1], 1)


def line_intersection(l1, l2, p):
    A, B, C = l1
    D, E, F = l2
    return ((B * F - C * E) % p,
            (C * D - A * F) % p,
            (A * E - B * D) % p)


def canonical_point(q, p):
    for coord in q:
        c = coord % p
        if c:
            inv = pow(c, p - 2, p)
            return ((q[0] * inv) % p, (q[1] * inv) % p, (q[2] * inv) % p)
    raise ValueError("zero projective point (coincident lines)")


def local_form(line, q, p):
    """Linear part of line at projective point q in a local chart at q."""
    A, B, C = line
    u0, v0, w0 = q
    if w0 % p:
        return (A % p, B % p)
    if v0 % p:
        return (A % p, C % p)
    return (B % p, C % p)


# ---------------------------------------------------------------------------
# Labels, points, pair sums, validation, incidence
# ---------------------------------------------------------------------------

def rand_label(rng, r):
    return (rng.randrange(r), rng.randrange(r))


def point_from_label(curve, G, Q, label):
    a, c = label
    return curve.add(curve.mul(a, G), curve.mul(c, Q))


def labels_to_points(curve, G, Q, labels):
    return [[point_from_label(curve, G, Q, lab) for lab in color] for color in labels]


def form_pair_sums(curve, points):
    pair_lists = []
    for c in range(3):
        b = len(points[c])
        lst = []
        for i in range(b):
            for j in range(i + 1, b):
                s = curve.add(points[c][i], points[c][j])
                lst.append((i, j, s))
        pair_lists.append(lst)
    return pair_lists


def build_lines_and_meta(pair_lists):
    lines = []
    meta = []  # (color, pair_index, i, j)
    colors = []
    for c in range(3):
        for pi, (i, j, P) in enumerate(pair_lists[c]):
            lines.append(dual_line(P))
            meta.append((c, pi, i, j))
            colors.append(c)
    return lines, meta, colors


def build_incidence(lines, colors, p, track_first_cross=True):
    D = len(lines)
    pts = {}
    pair_steps = 0
    first_cross_step = None
    for i in range(D):
        li = lines[i]
        for j in range(i + 1, D):
            q = line_intersection(li, lines[j], p)
            key = canonical_point(q, p)
            s = pts.get(key)
            if s is None:
                s = set()
                pts[key] = s
            s.add(i)
            s.add(j)
            pair_steps += 1
            if track_first_cross and first_cross_step is None and len(s) >= 3:
                cnt = [0, 0, 0]
                for idx in s:
                    cnt[colors[idx]] += 1
                if cnt == [1, 1, 1]:
                    first_cross_step = pair_steps
    return pts, pair_steps, first_cross_step


def quick_validate(curve, labels, points, pair_lists, p, r):
    """Returns (reject_reason, info).  info includes incidence / triples."""
    b = len(points[0])
    # Listed points nonzero and distinct across all lists.
    seen_pts = set()
    for c in range(3):
        for pt in points[c]:
            if pt is None:
                return "listed_point_identity", None
            if not curve.on_curve(pt):
                return "listed_point_not_on_curve", None
            if pt in seen_pts:
                return "duplicate_listed_point", None
            seen_pts.add(pt)
    # Pair sums nonzero and distinct across all colours.
    seen_s = set()
    D = 0
    for c in range(3):
        for i, j, s in pair_lists[c]:
            D += 1
            if s is None:
                return "pair_sum_identity", None
            if s in seen_s:
                return "duplicate_pair_sum", None
            seen_s.add(s)
    lines, meta, colors = build_lines_and_meta(pair_lists)
    # Distinct pair sums => distinct dual lines; still check coincidence.
    if len(set(lines)) != D:
        return "coincident_dual_lines", None
    pts_inc, pair_steps, first_cross = build_incidence(lines, colors, p)
    triple_counts = []
    max_conc = 0
    for key, s in pts_inc.items():
        m = len(s)
        if m > max_conc:
            max_conc = m
        if m >= 3:
            cnt = [0, 0, 0]
            for idx in s:
                cnt[colors[idx]] += 1
            triple_counts.append(tuple(cnt))
    if max_conc > 3:
        return "fourfold_concurrence", None
    info = {
        "D": D,
        "lines": lines,
        "meta": meta,
        "colors": colors,
        "incidence": pts_inc,
        "pair_steps": pair_steps,
        "first_cross_step": first_cross,
        "max_conc": max_conc,
        "triple_counts": triple_counts,
        "all_triples": len(triple_counts),
    }
    return None, info


def compute_subset_lengths(info, p):
    """
    For every nonempty colour subset S, sum exact local quotient dimensions
    over all geometric singular points of F_S.  Uses the full union incidence
    to find candidate projective points, then computes the local ideal from
    only the lines of S through that point.
    """
    masks = (1, 2, 4, 3, 5, 6, 7)
    names = {1: "0", 2: "1", 4: "2", 3: "01", 5: "02", 6: "12", 7: "012"}
    lines = info["lines"]
    colors = info["colors"]
    meta = info["meta"]
    D = info["D"]
    M = len(meta) // 3
    mask_sizes = {1: M, 2: M, 4: M, 3: 2 * M, 5: 2 * M, 6: 2 * M, 7: 3 * M}
    L = {mask: 0 for mask in masks}
    excess_calc = {mask: 0 for mask in masks}
    local_calls = 0
    hilbert_examples = {}
    t0 = time.perf_counter()
    for q, inc in info["incidence"].items():
        inc_sorted = sorted(inc)
        # local linear form of each incident line at q
        forms_here = {idx: local_form(lines[idx], q, p) for idx in inc_sorted}
        counts = [0, 0, 0]
        for idx in inc_sorted:
            counts[colors[idx]] += 1
        cache = {}
        for mask in masks:
            sel = tuple(idx for idx in inc_sorted if mask & (1 << colors[idx]))
            m = len(sel)
            if m < 2:
                continue
            key = sel
            if key in cache:
                dim = cache[key]
            else:
                forms = [forms_here[idx] for idx in sel]
                dim, hilbert = local_quotient_dim(forms, p)
                local_calls += 1
                if dim is None:
                    raise RuntimeError("coincident local line factors")
                expected = (m - 1) * (m - 1)
                if dim != expected:
                    raise RuntimeError(
                        "non-ordinary local quotient: m=%d dim=%d expected=%d"
                        % (m, dim, expected)
                    )
                cache[key] = dim
                if m == 3 and "triple" not in hilbert_examples:
                    hilbert_examples["triple"] = hilbert
                if m == 2 and "node" not in hilbert_examples:
                    hilbert_examples["node"] = hilbert
            L[mask] += dim
            if m >= 3:
                excess_calc[mask] += (m - 1) * (m - 2) // 2
    dt = time.perf_counter() - t0
    # Exact combinatorial check: L_S = C(D_S,2) + sum_{q} C(m_S(q)-1,2)
    check_ok = True
    for mask in masks:
        ds = mask_sizes[mask]
        expect = ds * (ds - 1) // 2 + excess_calc[mask]
        if L[mask] != expect:
            check_ok = False
    E = L[7] - L[3] - L[5] - L[6] + L[1] + L[2] + L[4]
    union_excess = L[7] - (3 * M) * (3 * M - 1) // 2
    cross_triples = sum(1 for c in info["triple_counts"] if c == (1, 1, 1))
    all_triples = len(info["triple_counts"])
    return {
        "masks": masks,
        "names": names,
        "mask_sizes": mask_sizes,
        "L": L,
        "E": E,
        "check_ok": check_ok,
        "union_excess": union_excess,
        "cross_triples": cross_triples,
        "all_triples": all_triples,
        "local_calls": local_calls,
        "hilbert_examples": hilbert_examples,
        "time": dt,
    }


# ---------------------------------------------------------------------------
# Direct baseline (meet-in-the-middle on the cubic group)
# ---------------------------------------------------------------------------

def baseline_search(curve, pair_lists):
    """M^2 group additions/lookups; O(M) memory hash on colour 2."""
    map2 = {}
    for idx, (i, j, s) in enumerate(pair_lists[2]):
        map2[s] = idx
    lookups = 0
    first_hit = None
    hits = []
    t0 = time.perf_counter()
    for idx0, (i0, j0, s0) in enumerate(pair_lists[0]):
        for idx1, (i1, j1, s1) in enumerate(pair_lists[1]):
            t = curve.neg(curve.add(s0, s1))
            lookups += 1
            idx2 = map2.get(t)
            if idx2 is not None:
                if first_hit is None:
                    first_hit = lookups
                hits.append((idx0, idx1, idx2))
    dt = time.perf_counter() - t0
    return hits, lookups, first_hit, dt


def recover_hit(curve, pair_lists, labels, hit, r, w, G, Q):
    """Recover x = -A/C mod r from six-term relation; discard C=0."""
    idx0, idx1, idx2 = hit
    selected = []
    for c, pi in enumerate((idx0, idx1, idx2)):
        i, j, s = pair_lists[c][pi]
        selected.append((c, i, j, s))
    # six distinct listed entries and relation sum
    six_labels = []
    for c, i, j, s in selected:
        six_labels.append(labels[c][i])
        six_labels.append(labels[c][j])
    A = sum(lab[0] for lab in six_labels) % r
    C = sum(lab[1] for lab in six_labels) % r
    # verify collinearity via group law on pair sums
    s0, s1, s2 = [rec[3] for rec in selected]
    sum_O = curve.add(curve.add(s0, s1), s2) is None
    # also verify directly from the six listed points is O(P) (pair sums ensure)
    if C == 0:
        return {
            "status": "discarded_zero_target_coefficient",
            "A": A, "C": C, "C_bits": 0,
            "relation_sum_O": sum_O,
            "x_cand": None, "verified": False, "six_labels": six_labels,
        }
    x_cand = (-A * pow(C, r - 2, r)) % r
    verified = (x_cand == w) and (curve.mul(x_cand, G) == Q)
    return {
        "status": "recovered",
        "A": A, "C": C, "C_bits": C.bit_length(),
        "relation_sum_O": sum_O,
        "x_cand": x_cand, "verified": verified, "six_labels": six_labels,
    }


# ---------------------------------------------------------------------------
# Dense degree-D product expansion (measurement only; stop-rule object)
# ---------------------------------------------------------------------------

def dense_mul_linear(poly, line, p):
    """
    poly[degree d]: rows i=0..d, row i has length d-i+1 for j=0..d-i,
    coefficient of U^i V^j W^(d-i-j).  Multiply by A U + B V + C W.
    """
    d = len(poly) - 1
    A, B, C = line
    new = [[0] * (d + 2 - i) for i in range(d + 2)]
    for i in range(d + 2):
        row = new[i]
        for j in range(d + 2 - i):
            val = 0
            if i >= 1:
                val += A * poly[i - 1][j]       # A U
            if j >= 1 and i <= d:
                val += B * poly[i][j - 1]       # B V
            if i <= d and j < len(poly[i]):
                val += C * poly[i][j]           # C W
            row[j] = val % p
    return new


def dense_stats(poly):
    count = 0
    nonzero = 0
    maxbits = 0
    for row in poly:
        for v in row:
            count += 1
            if v:
                nonzero += 1
                bl = int(v).bit_length()
                if bl > maxbits:
                    maxbits = bl
    return count, nonzero, maxbits


def dense_object_bytes(obj):
    if isinstance(obj, list):
        return sys.getsizeof(obj) + sum(dense_object_bytes(x) for x in obj)
    return sys.getsizeof(obj)


def deep_python_bytes(obj):
    seen = set()
    def rec(o):
        oid = id(o)
        if oid in seen:
            return 0
        seen.add(oid)
        sz = sys.getsizeof(o)
        if isinstance(o, dict):
            for k, v in o.items():
                sz += rec(k) + rec(v)
        elif isinstance(o, (list, tuple, set, frozenset)):
            for x in o:
                sz += rec(x)
        return sz
    return rec(obj)


def dense_expand(lines, p):
    t0 = time.perf_counter()
    poly = [[1]]
    for line in lines:
        poly = dense_mul_linear(poly, line, p)
    dt = time.perf_counter() - t0
    count, nonzero, maxbits = dense_stats(poly)
    return poly, count, nonzero, maxbits, dt


def dense_eval_fg(poly, q, p):
    """Evaluate F and its three homogeneous partials at q=(u,v,w)."""
    D = len(poly) - 1
    u, v, w = q
    pu = [1] * (D + 1)
    pv = [1] * (D + 1)
    pw = [1] * (D + 1)
    for k in range(1, D + 1):
        pu[k] = (pu[k - 1] * u) % p
        pv[k] = (pv[k - 1] * v) % p
        pw[k] = (pw[k - 1] * w) % p
    F = 0
    Fu = 0
    Fv = 0
    Fw = 0
    for i in range(D + 1):
        row = poly[i]
        for j in range(len(row)):
            k = D - i - j
            c = row[j]
            if not c:
                continue
            F = (F + c * pu[i] % p * pv[j] % p * pw[k]) % p
            if i:
                Fu = (Fu + c * i * pu[i - 1] % p * pv[j] % p * pw[k]) % p
            if j:
                Fv = (Fv + c * j * pu[i] % p * pv[j - 1] % p * pw[k]) % p
            if k:
                Fw = (Fw + c * k * pu[i] % p * pv[j] % p * pw[k - 1]) % p
    return F, Fu, Fv, Fw


def eval_product_lines(lines, q, p):
    val = 1
    for A, B, C in lines:
        val = (val * ((A * q[0] + B * q[1] + C * q[2]) % p)) % p
    return val


# ---------------------------------------------------------------------------
# Scenario construction (attempt + resample loop)
# ---------------------------------------------------------------------------

def stable_seed(b, tag):
    s = b * 1000003 + 17
    for ch in tag:
        s = (s * 131 + ord(ch)) % (2 ** 31 - 1)
    return s


def adjust_label_for_exponent(rng, r, w, s_new):
    c_new = rng.randrange(r)
    a_new = (s_new - w * c_new) % r
    return (a_new, c_new)


def make_scenario(kind, curve, r, G, Q, w, b, max_attempts=400):
    rng = random.Random(stable_seed(b, kind))
    rejected = []
    attempts = 0
    for attempt in range(1, max_attempts + 1):
        attempts = attempt
        labels = [[rand_label(rng, r) for _ in range(b)] for _ in range(3)]
        planted_pairs = None
        if kind in ("planted_cross", "zero_coeff"):
            # random pair in each colour (not always the first pair)
            planted_pairs = []
            for c in range(3):
                i, j = sorted(rng.sample(range(b), 2))
                planted_pairs.append((c, i, j))
            pairs = planted_pairs
            if kind == "planted_cross":
                # exponents relative to G: s = a + w c mod r
                total = 0
                for c, i, j in pairs:
                    for idx in (i, j):
                        a, cc = labels[c][idx]
                        total = (total + a + w * cc) % r
                c, i, j = pairs[2]
                a_old, c_old = labels[c][j]
                s_old = (a_old + w * c_old) % r
                s_new = (s_old - total) % r
                labels[c][j] = adjust_label_for_exponent(rng, r, w, s_new)
            else:
                # six selected labels with sum a = sum c = 0 (zero target coeff)
                six = []
                for c, i, j in pairs:
                    six.append((c, i))
                    six.append((c, j))
                sa = 0
                sc = 0
                for c, idx in six[:-1]:
                    a, cc = labels[c][idx]
                    sa = (sa + a) % r
                    sc = (sc + cc) % r
                labels[six[-1][0]][six[-1][1]] = ((-sa) % r, (-sc) % r)
        elif kind == "planted_monochrome":
            # Use three pairs sharing a random point p0.  (Three *disjoint*
            # pairs whose sum is O force the total of the six points to be O,
            # making all 15 perfect-matching triples of K6 concurrent -- not
            # a one-triple control.)
            p0 = rng.randrange(b)
            others = rng.sample([x for x in range(b) if x != p0], 3)
            pairs_idx = [(p0, o) for o in others]
            adjust_idx = others[-1]
            # multiplicity of each point in the selected pair set
            mult = [0] * b
            total = 0
            for i, j in pairs_idx:
                for idx in (i, j):
                    mult[idx] += 1
            for idx in range(b):
                if mult[idx]:
                    a, cc = labels[0][idx]
                    total = (total + mult[idx] * (a + w * cc)) % r
            a_old, c_old = labels[0][adjust_idx]
            s_old = (a_old + w * c_old) % r
            s_new = (s_old - total) % r  # mult[adjust_idx] == 1
            labels[0][adjust_idx] = adjust_label_for_exponent(rng, r, w, s_new)
        elif kind == "generic":
            pass
        elif kind in ("dup_within", "dup_cross", "dup_listed"):
            # deliberate invalid sample is constructed only on first attempt;
            # after rejection we resample the affected points freshly.
            if attempt == 1:
                if kind == "dup_within":
                    # in colour 0: s3 = s0 + s1 - s2  => P0+P1 = P2+P3
                    s = []
                    for idx in range(3):
                        a, cc = labels[0][idx]
                        s.append((a + w * cc) % r)
                    s3 = (s[0] + s[1] - s[2]) % r
                    labels[0][3] = adjust_label_for_exponent(rng, r, w, s3)
                elif kind == "dup_cross":
                    # colour 1: points 0,1 chosen so P10+P11 = P00+P01
                    s00 = (labels[0][0][0] + w * labels[0][0][1]) % r
                    s01 = (labels[0][1][0] + w * labels[0][1][1]) % r
                    target = (s00 + s01) % r
                    s10 = rng.randrange(r)
                    s11 = (target - s10) % r
                    labels[1][0] = adjust_label_for_exponent(rng, r, w, s10)
                    labels[1][1] = adjust_label_for_exponent(rng, r, w, s11)
                elif kind == "dup_listed":
                    # copy colour-0 point 0 into colour 1 point 0
                    labels[1][0] = labels[0][0]
        else:
            raise ValueError(kind)
        points = labels_to_points(curve, G, Q, labels)
        pair_lists = form_pair_sums(curve, points)
        reason, info = quick_validate(curve, labels, points, pair_lists, curve.p, r)
        if reason is not None:
            rejected.append(reason)
            continue
        tc = info["triple_counts"]
        if kind == "planted_cross":
            if not (len(tc) == 1 and tc[0] == (1, 1, 1)):
                rejected.append("accidental_triple_pattern")
                continue
        elif kind == "zero_coeff":
            if not (len(tc) == 1 and tc[0] == (1, 1, 1)):
                rejected.append("accidental_triple_pattern")
                continue
            # verify the planted relation really has zero target coefficient
            six = []
            for c, i, j in planted_pairs:
                six.append(labels[c][i])
                six.append(labels[c][j])
            if sum(lab[1] for lab in six) % r != 0:
                raise RuntimeError("zero_coeff construction failed")
        elif kind == "planted_monochrome":
            if not (len(tc) == 1 and tc[0] == (3, 0, 0)):
                rejected.append("accidental_triple_pattern")
                continue
        elif kind == "generic":
            if len(tc) != 0:
                rejected.append("accidental_triple_pattern")
                continue
        elif kind.startswith("dup_"):
            # First attempt should have been rejected; if a resample after
            # attempt 1 is clean, accept it as a generic clean arrangement.
            if len(tc) != 0:
                rejected.append("accidental_triple_pattern")
                continue
        return {
            "kind": kind,
            "labels": labels,
            "points": points,
            "pair_lists": pair_lists,
            "info": info,
            "attempts": attempts,
            "rejected": rejected,
        }
    raise RuntimeError("too many attempts for %s" % kind)


# ---------------------------------------------------------------------------
# Dense expansion cost measurement for an arrangement
# ---------------------------------------------------------------------------

def measure_dense_for_info(info, p, full_table=False):
    lines = info["lines"]
    colors = info["colors"]
    masks = (1, 2, 4, 3, 5, 6, 7)
    names = {1: "0", 2: "1", 4: "2", 3: "01", 5: "02", 6: "12", 7: "012"}
    rows = {}
    total_time = 0.0
    largest_coeffs = 0
    largest_bits = 0
    largest_bytes = 0
    all_correct = True
    rng = random.Random(12345)
    q_test = (rng.randrange(1, p), rng.randrange(1, p), rng.randrange(1, p))
    for mask in masks:
        sub_lines = [lines[idx] for idx in range(len(lines))
                     if mask & (1 << colors[idx])]
        poly, count, nonzero, maxbits, dt = dense_expand(sub_lines, p)
        total_time += dt
        raw_bits = count * p.bit_length()
        obj_bytes = dense_object_bytes(poly)
        # correctness of dense expansion by evaluation at a random point
        ev_dense = 0
        u, v, w = q_test
        D = len(poly) - 1
        pur = [1] * (D + 1)
        pvr = [1] * (D + 1)
        pwr = [1] * (D + 1)
        for k in range(1, D + 1):
            pur[k] = pur[k - 1] * u % p
            pvr[k] = pvr[k - 1] * v % p
            pwr[k] = pwr[k - 1] * w % p
        for i in range(D + 1):
            row = poly[i]
            for j in range(len(row)):
                k = D - i - j
                if row[j]:
                    ev_dense = (ev_dense + row[j] * pur[i] % p * pvr[j] % p * pwr[k]) % p
        ev_prod = eval_product_lines(sub_lines, q_test, p)
        if ev_dense != ev_prod:
            all_correct = False
        rows[mask] = {
            "name": names[mask], "D": len(sub_lines), "coeffs": count,
            "nonzero": nonzero, "maxbits": maxbits, "time": dt,
            "raw_bits": raw_bits, "obj_bytes": obj_bytes,
            "poly": poly if mask == 7 else None,
        }
        if count > largest_coeffs:
            largest_coeffs = count
            largest_bits = raw_bits
            largest_bytes = obj_bytes
    return {
        "rows": rows,
        "total_time": total_time,
        "largest_coeffs": largest_coeffs,
        "largest_bits": largest_bits,
        "largest_bytes": largest_bytes,
        "all_correct": all_correct,
        "poly_all": rows[7]["poly"],
    }


def macaulay_shape(D):
    """Size of the degree-(2D-2) graded matrix for J=(F_U,F_V,F_W)."""
    d = 2 * D - 2
    rows = (d + 1) * (d + 2) // 2
    gdeg = D - 1
    k = d - gdeg
    cols = 3 * ((k + 1) * (k + 2) // 2)
    return d, rows, cols, rows * cols


def derivative_coeff_count(D):
    return D * (D + 1) // 2  # monomials of degree D-1 in 3 variables


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    out = []
    def P(s=""):
        out.append(s)
        print(s)

    P("C12 direction 01 toy -- triple point detected by excess length of a singular scheme")
    P("Deterministic stdlib-only; exact small-field arithmetic; no ECDLP exponent claim.")
    P("=" * 94)

    # ------------------------------------------------------------------
    # 0. Symbolic / rational local algebra checks
    # ------------------------------------------------------------------
    P("0. LOCAL QUOTIENT DIMENSIONS (exact, rational and finite-field)")
    node_forms = [(1, 0), (0, 1)]
    triple_forms = [(1, 0), (0, 1), (1, 1)]
    four_forms = [(1, 0), (0, 1), (1, 1), (1, 2)]
    for name, forms in (("node (2 lines)", node_forms),
                        ("ordinary triple (3 lines)", triple_forms),
                        ("ordinary fourfold (4 lines)", four_forms)):
        dim, hil = local_quotient_dim_rational(forms)
        P("  Q: %-27s dim=%d  Hilbert=%s" % (name, dim, hil))
    # Three nonconcurrent lines (triangle): three separate nodes.
    tri_local = [([(1, 0), (0, 1)]), ([(1, 0), (1, 1)]), ([(0, 1), (1, 1)])]
    tri_dims = [local_quotient_dim_rational(f)[0] for f in tri_local]
    P("  Q: 3 general lines (3 separate nodes): local dims=%s sum=%d vs triple=4 (excess 1)"
      % (tri_dims, sum(tri_dims)))
    # Also verify over the toy prime field below after p is chosen.
    P("  Length rule: ordinary m-fold point => local Jacobian length (m-1)^2:")
    P("    m=2 -> 1, m=3 -> 4, m=4 -> 9; three pairs of lines not concurrent -> 3.")
    P("")

    # ------------------------------------------------------------------
    # 1. Curve parameter selection (deterministic, charged)
    # ------------------------------------------------------------------
    P("1. PARAMETER SELECTION (ordinary prime-field curve, prime order r)")
    t_param = time.perf_counter()
    p = 300007
    while not (p % 4 == 3 and is_prime(p)):
        p += 2
    rng_curve = random.Random(123)
    curve = None
    tries = 0
    for trial in range(1, 80):
        a = rng_curve.randrange(p)
        bcoef = rng_curve.randrange(p)
        if (4 * a * a * a + 27 * bcoef * bcoef) % p == 0:
            continue
        tries += 1
        N = point_count(p, a, bcoef)
        if N != p + 1 and is_prime(N):
            curve = Curve(p, a, bcoef, N)
            r = N
            break
    if curve is None:
        raise RuntimeError("no prime-order curve found")
    # Verify smooth/ordinary and primality
    assert (4 * curve.a ** 3 + 27 * curve.b ** 2) % p != 0
    assert is_prime(r)
    assert curve.r != p + 1  # ordinary (trace != 0)
    # Check random point generation works and generator order r
    rng_gen = random.Random(999)
    G0 = curve.random_point(rng_gen)
    assert curve.mul(r, G0) is None and G0 is not None
    t_param = time.perf_counter() - t_param
    P("  p=%d (%d bits, p mod 4=3), E: y^2 = x^3 + %d x + %d" %
      (p, p.bit_length(), curve.a, curve.b))
    P("  #E(F_p)=r=%d (%d bits), prime=%s, ordinary(trace!=0)=%s"
      % (r, r.bit_length(), is_prime(r), curve.r != p + 1))
    P("  parameter search: %d point-count trial(s), time=%.3f s (charged)" % (tries, t_param))
    P("")

    # Finite-field local dimensions for the same small forms:
    for name, forms in (("node", node_forms), ("ordinary_triple", triple_forms),
                        ("ordinary_fourfold", four_forms)):
        dim, hil = local_quotient_dim(forms, p)
        P("  F_p: %-18s dim=%d Hilbert=%s" % (name, dim, hil))
    P("")

    # Synthetic off-cubic fourfold control: 4 lines through one point with
    # colour counts (2,1,1).  Inclusion-exclusion gives 1 but there are 2
    # cross-colour triples (choosing either colour-0 line), and local length
    # is 9 not 1+1+1 etc.  Validator rejects max concurrency > 3.
    ff_forms = {0: [(1, 0), (0, 1)], 1: [(1, 1)], 2: [(1, 2)]}
    ff_masks = (1, 2, 4, 3, 5, 6, 7)
    ff_L = {}
    for mask in ff_masks:
        sel = []
        for c in range(3):
            if mask & (1 << c):
                sel.extend(ff_forms[c])
        if len(sel) < 2:
            ff_L[mask] = 0
        else:
            ff_L[mask] = local_quotient_dim(sel, p)[0]
    ff_E = ff_L[7] - ff_L[3] - ff_L[5] - ff_L[6] + ff_L[1] + ff_L[2] + ff_L[4]
    P("  OFF-CUBIC FOURFOLD CONTROL (lines u, v | u+v | u+2v, counts (2,1,1)):")
    P("    L_0=%d L_1=%d L_2=%d L_01=%d L_02=%d L_12=%d L_012=%d" %
      (ff_L[1], ff_L[2], ff_L[4], ff_L[3], ff_L[5], ff_L[6], ff_L[7]))
    P("    IE E=%d, cross-colour triples=2, local dim=9: REJECT (max concurrency 4)." % ff_E)
    P("")

    # ------------------------------------------------------------------
    # 2. Main scenarios b=4,6,8
    # ------------------------------------------------------------------
    P("2. EXACT SCENARIOS b=4,6,8")
    P("   masks: 0,1,2 = one colour; 01,02,12 = two colours; 012 = all three.")
    P("   E = L_012 - L_01 - L_02 - L_12 + L_0 + L_1 + L_2.")
    P("   For ordinary cubic arrangements max concurrency<=3, E = # cross-colour triples (1,1,1).")
    P("")
    scenario_reports = {}
    all_dense_largest = None
    largest_overall = None
    for b in (4, 6, 8):
        M = b * (b - 1) // 2
        D = 3 * M
        P("-" * 94)
        P("b=%d  M=C(b,2)=%d lines/colour, D=3M=%d lines, N=b^2=%d, D/N=%.4f"
          % (b, M, D, b * b, D / (b * b)))
        P("-" * 94)
        for kind in ("planted_cross", "planted_monochrome", "generic", "zero_coeff"):
            t_scen = time.perf_counter()
            # fresh unrelated generator and fresh target per scenario
            rng_side = random.Random(stable_seed(b, kind + "_generator"))
            G = curve.random_point(rng_side)
            w = rng_side.randrange(1, r)
            Q = curve.mul(w, G)
            t_list0 = time.perf_counter()
            sc = make_scenario(kind, curve, r, G, Q, w, b)
            labels = sc["labels"]
            points = sc["points"]
            pair_lists = sc["pair_lists"]
            info = sc["info"]
            attempts = sc["attempts"]
            rejected = sc["rejected"]
            t_scenario_construct = time.perf_counter() - t_scen

            # Measure pair formation and dualisation cleanly from the stored
            # points (construction/attempts time is t_scenario_construct).
            t_pf0 = time.perf_counter()
            _pl = form_pair_sums(curve, points)
            t_pair = time.perf_counter() - t_pf0
            lines = info["lines"]
            t_dual0 = time.perf_counter()
            _lines = [dual_line(s) for c in range(3) for (_, _, s) in pair_lists[c]]
            t_dual = time.perf_counter() - t_dual0

            t_inc0 = time.perf_counter()
            _pts, _ps, _fc = build_incidence(lines, info["colors"], p)
            t_inc = time.perf_counter() - t_inc0

            lengths = compute_subset_lengths(info, p)

            # baseline search
            hits, lookups, first_hit, t_base = baseline_search(curve, pair_lists)
            # recovery for hits (including zero coeff) and its timing
            t_rec0 = time.perf_counter()
            recs = []
            for hit in hits:
                recs.append(recover_hit(curve, pair_lists, labels, hit, r, w, G, Q))
            t_rec = time.perf_counter() - t_rec0

            # dense expansion measurement
            dense = measure_dense_for_info(info, p)
            poly_all = dense["poly_all"]
            # verify dense F_all at planted/zero triple point if present
            planted_q_check = None
            if kind in ("planted_cross", "zero_coeff"):
                # find the unique cross triple point key
                qkey = None
                for key, inc in info["incidence"].items():
                    cnt = [0, 0, 0]
                    for idx in inc:
                        cnt[info["colors"][idx]] += 1
                    if cnt == [1, 1, 1]:
                        qkey = key
                        break
                if qkey is not None:
                    planted_q_check = dense_eval_fg(poly_all, qkey, p)

            # Output scenario record
            P("")
            P("[b=%d %s] attempts=%d rejected=%s" % (b, kind, attempts, rejected))
            P("  validation: 3b=%d listed pts distinct/nonzero; D=%d pair sums distinct/nonzero; "
              "max concurrency=%d; triple points=%d %s"
              % (3 * b, D, info["max_conc"], info["all_triples"],
                 _triple_breakdown(info)))
            P("  lengths (exact local quotient sums):")
            P("    S    colors D_S  L_S     check(C(D_S,2)+excess)")
            for mask in lengths["masks"]:
                ds = lengths["mask_sizes"][mask]
                P("    %-4s %-6s %-4d %-7d %-7d" % (
                    _mask_label(mask), _mask_colors(mask), ds,
                    lengths["L"][mask],
                    ds * (ds - 1) // 2 + _excess_for_mask(info, mask)))
            P("  E = %d - %d - %d - %d + %d + %d + %d = %d; cross_triples=%d; "
              "union_excess=L_012-C(D,2)=%d; formula_check=%s; local_quotient_calls=%d; time=%.5f s"
              % (lengths["L"][7], lengths["L"][3], lengths["L"][5], lengths["L"][6],
                 lengths["L"][1], lengths["L"][2], lengths["L"][4],
                 lengths["E"], lengths["cross_triples"], lengths["union_excess"],
                 lengths["check_ok"], lengths["local_calls"], lengths["time"]))
            P("  local Hilbert examples: node=%s triple=%s" %
              (lengths["hilbert_examples"].get("node"),
               lengths["hilbert_examples"].get("triple")))
            if recs:
                for rec in recs:
                    if rec["status"] == "recovered":
                        P("  recovery: status=recovered A=%d C=%d (C bits=%d) x_cand=%d verified=%s relation_sum_O=%s (extract+verify time=%.5f s)"
                          % (rec["A"], rec["C"], rec["C_bits"], rec["x_cand"],
                             rec["verified"], rec["relation_sum_O"], t_rec))
                    else:
                        P("  recovery: status=%s A=%d C=%d relation_sum_O=%s (DISCARDED, extract time=%.5f s)"
                          % (rec["status"], rec["A"], rec["C"], rec["relation_sum_O"], t_rec))
            else:
                P("  recovery: no cross-colour hit (nothing to recover; recovery time=%.5f s)" % t_rec)
            if planted_q_check is not None:
                Fval, Fu, Fv, Fw = planted_q_check
                P("  dense F_all check at planted triple q: F=%d, F_U=%d, F_V=%d, F_W=%d (all zero=%s)"
                  % (Fval, Fu, Fv, Fw, Fval == 0 and Fu == 0 and Fv == 0 and Fw == 0))
            P("  costs: list+attempts(+quick validation)=%.5f s; pair_formation 3M=%d sums=%.5f s; dualisation D=%d lines=%.5f s"
              % (t_scenario_construct, 3 * M, t_pair, D, t_dual))
            P("  costs: incidence pairs=%d time=%.5f s; first_cross_pair_step=%s / %d; baseline lookups M^2=%d time=%.5f s hits=%d first_hit_lookup=%s"
              % (info["pair_steps"], t_inc, info["first_cross_step"], info["pair_steps"],
                 M * M, t_base, len(hits), first_hit))
            distinct_pts = len(info["incidence"])
            raw_inc_bits = distinct_pts * 3 * p.bit_length()
            inc_py_bytes = deep_python_bytes(info["incidence"])
            label_bits = 3 * b * 2 * r.bit_length()
            L_max_bits = max(lengths["L"].values()).bit_length()
            P("  memory/bits: p_bits=%d r_bits=%d label_bits=%d D_line_coords_bits~%d; "
              "distinct_singular_pts=%d raw_inc_coord_bits=%d inc_python_bytes=%d; L_max_bits=%d"
              % (p.bit_length(), r.bit_length(), label_bits, D * 3 * p.bit_length(),
                 distinct_pts, raw_inc_bits, inc_py_bytes, L_max_bits))
            P("  validation note: max_incidence<=3 is forced on a smooth cubic (line meets E in <=3 distinct points); "
              "validator rejects >3 (see off-cubic fourfold control).")
            # dense table
            P("  dense expansion per colour subset (degree D_S, homogeneous in U,V,W mod p):")
            P("    S    D_S  coeffs  nonzero  max_coeff_bits  time_s")
            for mask in (1, 2, 4, 3, 5, 6, 7):
                rr = dense["rows"][mask]
                P("    %-4s %-4d %-7d %-8d %-15d %.5f" % (
                    rr["name"], rr["D"], rr["coeffs"], rr["nonzero"],
                    rr["maxbits"], rr["time"]))
            rr7 = dense["rows"][7]
            dmat, rows_m, cols_m, entries_m = macaulay_shape(D)
            P("    dense all-subset total time=%.5f s; largest F_all: %d coeffs, raw payload=%d bits, "
              "python_bytes=%d" % (dense["total_time"], rr7["coeffs"], rr7["raw_bits"],
                                   rr7["obj_bytes"]))
            P("    derivatives: deg(D-1)=%d has %d coeffs each; 3 partials=%d coeffs; "
              "Macaulay degree d=2D-2=%d: rows=%d cols=%d entries=%d (NOT FORMED)"
              % (D - 1, derivative_coeff_count(D), 3 * derivative_coeff_count(D),
                 dmat, rows_m, cols_m, entries_m))
            if dense["largest_coeffs"] and (all_dense_largest is None or
                                           dense["largest_coeffs"] > all_dense_largest[0]):
                all_dense_largest = (dense["largest_coeffs"], dense["largest_bits"],
                                     dense["largest_bytes"], b, kind, D)
            # Track largest single Python object overall (incidence dict vs dense F)
            largest_obj = max(inc_py_bytes, dense["largest_bytes"])
            if largest_overall is None or largest_obj > largest_overall[0]:
                largest_overall = (
                    largest_obj, b, kind,
                    "incidence_dict" if inc_py_bytes >= dense["largest_bytes"] else "dense_F_all",
                    inc_py_bytes, dense["largest_bytes"],
                )
            P("  elapsed scenario (construction+lengths+baseline+dense)=%.5f s"
              % (time.perf_counter() - t_scen))
            scenario_reports[(b, kind)] = {
                "info": info, "lengths": lengths, "hits": hits, "recs": recs,
                "dense": dense, "first_hit": first_hit, "lookups": lookups,
                "attempts": attempts, "rejected": rejected,
                "inc_py_bytes": inc_py_bytes, "distinct_pts": distinct_pts,
            }
        P("")

    # ------------------------------------------------------------------
    # 3. Duplicate / resampling controls
    # ------------------------------------------------------------------
    P("=" * 94)
    P("3. DUPLICATE-POINT CONTROLS AND RESAMPLING")
    P("=" * 94)
    dup_reports = {}
    for b in (4, 6, 8):
        for kind in ("dup_within", "dup_cross", "dup_listed"):
            rng_side = random.Random(stable_seed(b, kind + "_generator"))
            G = curve.random_point(rng_side)
            w = rng_side.randrange(1, r)
            Q = curve.mul(w, G)
            sc = make_scenario(kind, curve, r, G, Q, w, b)
            reason = sc["rejected"][0] if sc["rejected"] else "none"
            # After rejection, make_scenario resampled to a clean generic
            # arrangement; validate its status.
            info = sc["info"]
            dup_reports[(b, kind)] = (reason, sc["attempts"], len(sc["rejected"]),
                                      len(info["triple_counts"]))
            P("  b=%d %-10s: first rejection=%s; total attempts=%d; rejected_samples=%d; "
              "accepted clean arrangement triples=%d"
              % (b, kind, reason, sc["attempts"], len(sc["rejected"]),
                 len(info["triple_counts"])))
    P("  Duplicate pair sums coincide as dual lines => repeated factor => non-isolated")
    P("  singular locus (infinite local length); rejected before any Jacobian work.")
    P("")

    # ------------------------------------------------------------------
    # 4. Generic Monte Carlo hit/miss (no planting)
    # ------------------------------------------------------------------
    P("=" * 94)
    P("4. GENERIC HIT/MISS MONTE CARLO (fresh generator/target/labels; baseline M^2)")
    P("=" * 94)
    mc_trials = 20
    for b in (4, 6, 8):
        M = b * (b - 1) // 2
        rng_mc = random.Random(stable_seed(b, "monte_carlo"))
        hits_total = 0
        recovered = 0
        discarded = 0
        verified = 0
        t_mc0 = time.perf_counter()
        hit_details = []
        for trial in range(mc_trials):
            G = curve.random_point(rng_mc)
            w = rng_mc.randrange(1, r)
            Q = curve.mul(w, G)
            labels = [[rand_label(rng_mc, r) for _ in range(b)] for _ in range(3)]
            points = labels_to_points(curve, G, Q, labels)
            pair_lists = form_pair_sums(curve, points)
            hits, lookups, first_hit, dt = baseline_search(curve, pair_lists)
            if hits:
                hits_total += 1
                for hit in hits:
                    rec = recover_hit(curve, pair_lists, labels, hit, r, w, G, Q)
                    if rec["status"] == "recovered":
                        recovered += 1
                        if rec["verified"]:
                            verified += 1
                    else:
                        discarded += 1
                    hit_details.append((trial, first_hit, rec["status"], rec["C"]))
        dt_mc = time.perf_counter() - t_mc0
        mu = M ** 3 * (1 - 1.0 / r) / r
        p_pois = 1.0 - math.exp(-mu)
        p_lb = mu / (1.0 + mu)
        P("  b=%d M=%d trials=%d: hit_trials=%d recovered=%d verified=%d discarded_zero_C=%d; "
          "M^2=%d; time=%.4f s" % (b, M, mc_trials, hits_total, recovered, verified,
                                   discarded, M * M, dt_mc))
        P("    theoretical mu=C(b,2)^3(1-1/r)/r=%.6g; Poisson 1-exp(-mu)=%.6g; lower mu/(1+mu)=%.6g; "
          "observed hit rate=%.4f" % (mu, p_pois, p_lb, hits_total / mc_trials))
        if hit_details:
            P("    generic hit details (trial, first_lookup, status, C): %s" % hit_details[:6])
    P("")

    # ------------------------------------------------------------------
    # 5. Asymptotic accounting and stop verdict
    # ------------------------------------------------------------------
    P("=" * 94)
    P("5. ASYMPTOTIC COST ACCOUNTING (one target; b=ceil(r^{1/6}), N=b^2)")
    P("=" * 94)
    P("  M=C(b,2)=(N-b)/2 ~ N/2; D=3M=3b(b-1)/2 = (3/2)N - O(sqrt N) = Theta(N).")
    P("  dense degree-D bivariate (or homogeneous P^2) polynomial has")
    P("    C(D+2,2)=((D+1)(D+2))/2 ~ (9/8)N^2 = Theta(N^2) coefficients.")
    P("  For each r bit-size n we print log2 of the leading costs (b~2^(n/6)):")
    P("  n(bits)  log2 N   log2(baseline M^2)  log2(dense coeffs)  log2(Macaulay entries)")
    for n in (64, 128, 256):
        logN = n / 3.0
        logM2 = 2 * logN - 2.0
        logDenseCoeff = 2 * logN + math.log2(9.0 / 8.0)
        logMac = 4 * logN + math.log2(15.1875)
        P("  %-7d  %-8.2f  %-19.2f  %-19.2f  %-22.2f"
          % (n, logN, logM2, logDenseCoeff, logMac))
    P("  Dense construction ops (sequential multiply by linear factor):")
    P("    sum_{d=0}^{D-1} C(d+3,2) = C(D+3,3) ~ D^3/6 = (9/16)N^3 + lower order field ops.")
    P("    Output-size-optimal fast product still needs Theta(N^2 polylog N) ops and")
    P("    Theta(N^2 n) peak bits for coefficients (vs budget N^{1+o(1)}).")
    P("  Graded saturation matrix J=(F_U,F_V,F_W) in degree d=2D-2:")
    P("    rows=C(d+2,2)~2D^2~4.5N^2; cols=3C(d-D+3,2)~1.5D^2~3.375N^2;")
    P("    entries~3D^4=15.1875 N^4 = Theta(N^4) field entries = Theta(nN^4) bits.")
    P("  Dense partials: 3*C(D+1,2)~3.375N^2 coeffs; with F ~4.5N^2 coeffs.")
    P("  Incidence/localisation: C(D,2)~1.125N^2 pair intersections and localisations;")
    P("    each local quotient depends on <=3 lines (O(1) work), but there are Theta(N^2)")
    P("    of them; grouping all points needs Theta(N^2 n) bits (streaming baseline O(Nn)).")
    P("  Setup: 3b points = 6b scalar mults ~O(b log r) group ops (sublinear in N);")
    P("    3b labels ~6bn bits; D lines ~4.5nN bits.")
    P("  Recovery/verification: O(1) field ops + O(log r) group ops; target coeff C bits<=n.")
    P("  Small presentation check: F and its 3 partials have an arithmetic-circuit")
    P("    product-tree/AD presentation of O(D log D) gates (no dense expansion), and")
    P("    the local quotient at a *supplied* point q uses <=3 incident lines, O(1).")
    P("    Neither yields the global excess: extracting it requires locating q or summing")
    P("    over Omega(N^2) singular points, currently Theta(N^2) pair enumeration or")
    P("    Theta(N^2) dense coefficients (Theta(N^4) graded saturation matrix entries).")
    P("  Hit probability: mu=C(b,2)^3(1-1/r)/r; at b=ceil(r^{1/6}), b^6/r in [1,1+o(1)],")
    P("    so mu -> 1/8; Poisson one-shot ~1-exp(-1/8)=%.4f; lower bound mu/(1+mu)=1/9=%.4f."
      % (1 - math.exp(-0.125), 1.0 / 9.0))
    P("    A one-shot constant-probability witness would need near-linear setup+detector;")
    P("    here construction/localisation is Theta(N^2), so expected cost/witness stays Theta(N^2).")
    P("    Ceiling: one-shot witness if construction+localisation near-linear AND hit prob")
    P("    constant (mu->1/8 gives ~0.1175).  Ceiling NOT reached: construction is Theta(N^2).")
    P("")
    if all_dense_largest is not None:
        P("  LARGEST DENSE POLYNOMIAL FORMED IN TOY: dense F_all: %d coefficients, raw=%d bits, "
          "Python bytes=%d (b=%d, %s, D=%d)"
          % (all_dense_largest[0], all_dense_largest[1], all_dense_largest[2],
             all_dense_largest[3], all_dense_largest[4], all_dense_largest[5]))
    if largest_overall is not None:
        P("  LARGEST SINGLE OBJECT OVERALL IN TOY: %s: Python bytes=%d at b=%d %s "
          "(incidence_dict bytes=%d; dense_F_all bytes=%d)"
          % (largest_overall[3], largest_overall[0], largest_overall[1], largest_overall[2],
             largest_overall[4], largest_overall[5]))
    P("  STOP VERDICT: dense degree-D expansion requires Theta(N^2) coefficients")
    P("  (N=b^2; D~1.5N).  Proposed dense/saturation implementation is STOPPED here.")
    P("  Exact toy local lengths were obtained by O(D^2) incidence+localisation instead;")
    P("  that too is Theta(N^2) (pair intersections), matching baseline M^2~N^2/4 in exponent.")
    P("  No near-linear presentation/localisation avoiding dense expansion or quadratic")
    P("  candidate enumeration was found.  No practical ECDLP / O(n^{1/3}) claim is made.")
    P("")
    P("Total runtime: %.3f s" % (time.perf_counter() - START_TIME))


def _mask_colors(mask):
    return "".join(str(c) for c in range(3) if mask & (1 << c))


def _mask_label(mask):
    return {1: "0", 2: "1", 4: "2", 3: "01", 5: "02", 6: "12", 7: "012"}[mask]


def _triple_breakdown(info):
    from collections import Counter
    cnt = Counter(info["triple_counts"])
    return "counts=" + str(dict(sorted(cnt.items())))


def _excess_for_mask(info, mask):
    # sum C(m_S(q)-1,2) over all points with m_S>=3
    colors = info["colors"]
    lines = info["lines"]
    excess = 0
    for q, inc in info["incidence"].items():
        m = sum(1 for idx in inc if mask & (1 << colors[idx]))
        if m >= 3:
            excess += (m - 1) * (m - 2) // 2
    return excess


if __name__ == "__main__":
    main()
