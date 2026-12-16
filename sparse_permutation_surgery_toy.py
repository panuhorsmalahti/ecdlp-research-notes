#!/usr/bin/env python3
"""
sparse_permutation_surgery_toy.py

Smallest exact falsifiable study of sparse surgery on explicitly solvable
permutation dynamics, for CODEX_NEXT_IDEAS_4.md Priority 10 (restricted /
special-curve track).

Ordinary prime-order prime-field toys: T101, T211, T1009.

ALL complete orbit/point tables and full disagreement counts below are
DIAGNOSTIC ONLY.  A deployable construction would need:
  - an injective encoding phi:E(Fp)->X with cheap rank/select;
  - an explicitly solvable S on X;
  - a compactly/cheaply constructible exception set E, NOT obtained by
    scanning/sorting the n-point orbit;
  - total T = C_phi + C_S + C_exceptions + O~(r C_jump), memory O(r),
    with r <= n^(1/3+o(1)).
No O(n^(1/3)) algorithm or claim is made.  The study is negative/stopped on
the natural coordinate encodings tested here.

Run:  python sparse_permutation_surgery_toy.py > sparse_permutation_surgery_output.txt
"""

import math
import os
import platform
import random
import sys
import time

SEED = 20261215
RANDOM_CONTROL_TRIALS = 50
PLANTING_TRIALS = 2
GEN_SHIFTS = (1, 2, 5)

# (name, p, a, b, n, G, fixture_Q)
# Same public fixtures as the workspace toy suite.
FIXTURES = [
    ("T101", 101, 59, 6, 107, (78, 4), (28, 28)),
    ("T211", 211, 166, 158, 227, (155, 121), (79, 79)),
    ("T1009", 1009, 1, 14, 1013, (0, 425), (779, 357)),
]

ORDERINGS = [
    "lex_affine_xy",
    "lex_affine_yx",
    "lex_projective_xyz",
    "lex_projective_zyx",
    "morton_xy",
    "bitrev_morton_xy",
    "bitrev_x_y",
]

ORDER_DESC = {
    "lex_affine_xy": "affine (x,y) lex, O last",
    "lex_affine_yx": "affine (y,x) lex, O last",
    "lex_projective_xyz": "projective (x:y:1) lex, O=(0:1:0)",
    "lex_projective_zyx": "projective (1:y:x) lex, O=(0:1:0)",
    "morton_xy": "interleaved bits of x,y (Morton), O last",
    "bitrev_morton_xy": "bit-reversed 2B-bit Morton integer, O last",
    "bitrev_x_y": "(bit-reversed B-bit x, y) lex, O last",
}

POSITIVE_SPECS = [
    ("rotation_surgery_r3", "rot", 3),
    ("rotation_surgery_r4", "rot", 4),
    ("rotation_surgery_r8", "rot", 8),
    ("two_cycle_surgery_r2", "prod", 2),
    ("four_cycle_surgery_r4", "prod", 4),
]


# ----------------------------------------------------------------------------
# Elliptic curve arithmetic (diagnostic orbit materialization)
# ----------------------------------------------------------------------------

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


def on_curve(P, p, a, b):
    if P is None:
        return True
    x, y = P
    return (y * y - (x * x * x + a * x + b)) % p == 0


def build_orbit(p, a, b, n, G):
    """Return pts[j]=[j]G (pts[0]=O) and point->j dict; verify order n."""
    assert on_curve(G, p, a, b)
    pts = [None]
    R = None
    for _ in range(1, n):
        R = point_add(R, G, p, a)
        pts.append(R)
    assert point_add(pts[-1], G, p, a) is None, "n*G != O"
    assert len(set(pts)) == n, "orbit not injective"
    assert all(on_curve(P, p, a, b) for P in pts)
    index = {P: j for j, P in enumerate(pts)}
    # verify [n]G = O and no earlier multiple is O (order exactly n)
    assert index[None] == 0 and len(index) == n
    return pts, index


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


def factorize(m):
    fs = []
    d = 2
    while d * d <= m:
        if m % d == 0:
            fs.append(d)
            while m % d == 0:
                m //= d
        d += 1 if d == 2 else 2
    if m > 1:
        fs.append(m)
    return fs


def primitive_root_prime(n):
    """Smallest primitive root modulo prime n (restricted-order auxiliary DLP)."""
    factors = factorize(n - 1)
    for g in range(2, n):
        if all(pow(g, (n - 1) // q, n) != 1 for q in factors):
            return g
    raise RuntimeError("no primitive root")


def mult_order(a, n):
    """Order of a in (Z/n)^* for prime n."""
    assert math.gcd(a, n) == 1
    order = n - 1
    for q in factorize(n - 1):
        while order % q == 0 and pow(a, order // q, n) == 1:
            order //= q
    return order


# ----------------------------------------------------------------------------
# Natural coordinate rank encodings -> Z/n
# ----------------------------------------------------------------------------

def interleave_bits(x, y, B):
    key = 0
    for t in range(B - 1, -1, -1):
        key = (key << 1) | ((x >> t) & 1)
        key = (key << 1) | ((y >> t) & 1)
    return key


def bitreverse(v, B):
    r = 0
    for _ in range(B):
        r = (r << 1) | (v & 1)
        v >>= 1
    return r


def natural_keys(name, pts, p, n):
    B = (p - 1).bit_length()
    keys = []
    for P in pts:
        if P is None:
            if name in ("lex_affine_xy", "lex_affine_yx"):
                k = (1, 0, 0)
            elif name == "lex_projective_xyz":
                k = (0, 1, 0)
            elif name == "lex_projective_zyx":
                k = (1, 0, 0)  # only reachable if O sorted with (1,0,0)? see below
            elif name in ("morton_xy", "bitrev_morton_xy"):
                k = (1, 0)
            elif name == "bitrev_x_y":
                k = (1, 0, 0)
            else:
                raise ValueError(name)
            keys.append(k)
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
        elif name == "bitrev_morton_xy":
            k = (0, bitreverse(interleave_bits(x, y, B), 2 * B))
        elif name == "bitrev_x_y":
            k = (0, bitreverse(x, B), y)
        else:
            raise ValueError(name)
        keys.append(k)
    # fix O's projective key consistently and assert injectivity of keys
    if name == "lex_projective_zyx":
        keys[0] = (0, 1, 0)
    assert len(set(keys)) == n, "keys not injective for %s" % name
    return keys


def phi_from_keys(keys, n):
    """phi[j] = rank of point [j]G under key order (injective bijection to Z/n)."""
    order = sorted(range(n), key=lambda j: keys[j])
    phi = [0] * n
    for pos, j in enumerate(order):
        phi[j] = pos
    assert sorted(phi) == list(range(n))
    return phi


def T_from_phi_shift(phi, shift, n):
    T = [0] * n
    for j in range(n):
        T[phi[j]] = phi[(j + shift) % n]
    return T


def count_disagreement(T, S):
    return sum(1 for i in range(len(T)) if T[i] != S[i])


def is_permutation(T, n):
    seen = [False] * n
    for v in T:
        if v < 0 or v >= n or seen[v]:
            return False
        seen[v] = True
    return True


def is_single_cycle(T):
    n = len(T)
    seen = [False] * n
    cur = 0
    cnt = 0
    while not seen[cur]:
        seen[cur] = True
        cnt += 1
        cur = T[cur]
    return cur == 0 and cnt == n


def cycle_count(T):
    n = len(T)
    seen = [False] * n
    c = 0
    for s in range(n):
        if not seen[s]:
            c += 1
            cur = s
            while not seen[cur]:
                seen[cur] = True
                cur = T[cur]
    return c


def mean_sd(xs):
    m = sum(xs) / len(xs)
    var = sum((x - m) ** 2 for x in xs) / len(xs)
    return m, math.sqrt(var)


def random_ncycle(n, rng):
    """Uniform random n-cycle: random ordering of 1..n-1 after 0."""
    rest = list(range(1, n))
    rng.shuffle(rest)
    seq = [0] + rest
    T = [0] * n
    for i in range(n):
        T[seq[i]] = seq[(i + 1) % n]
    return T


# ----------------------------------------------------------------------------
# Explicitly solvable comparison permutations S on X
# ----------------------------------------------------------------------------

class ExplicitPerm:
    """Permutation given as explicit directed cycles in S-order.

    Supports succ, pred, cycle_info, within-orbit distance, and jump in O(1)
    after O(n) description setup (cycles explicit for the toys; for a
    deployable S the cycle formula must be evaluated directly, not tabulated).
    """

    def __init__(self, n, cycles):
        self.n = n
        self.cycles = [list(c) for c in cycles]
        self.cid = [-1] * n
        self.pos = [0] * n
        self.cyc_len = []
        for cid, cyc in enumerate(self.cycles):
            L = len(cyc)
            assert L > 0
            self.cyc_len.append(L)
            for p, v in enumerate(cyc):
                assert 0 <= v < n and self.cid[v] == -1, "cycles not a partition"
                self.cid[v] = cid
                self.pos[v] = p
        assert all(c >= 0 for c in self.cid), "cycles do not cover domain"

    def succ(self, v):
        cyc = self.cycles[self.cid[v]]
        return cyc[(self.pos[v] + 1) % len(cyc)]

    def pred(self, v):
        cyc = self.cycles[self.cid[v]]
        return cyc[(self.pos[v] - 1) % len(cyc)]

    def cycle_info(self, v):
        c = self.cid[v]
        return c, self.pos[v], self.cyc_len[c]

    def dist(self, a, b):
        if self.cid[a] != self.cid[b]:
            return None
        return (self.pos[b] - self.pos[a]) % self.cyc_len[self.cid[a]]

    def jump(self, a, t):
        cyc = self.cycles[self.cid[a]]
        return cyc[(self.pos[a] + t) % len(cyc)]

    def as_array(self):
        return [self.succ(i) for i in range(self.n)]


def rotation_perm(n, step=1):
    step %= n
    assert math.gcd(step, n) == 1
    return ExplicitPerm(n, [[(t * step) % n for t in range(n)]])


def power_perm(P, m):
    """Explicit cycle decomposition of S^m."""
    n = P.n
    seen = [False] * n
    cycles = []
    for v in range(n):
        if not seen[v]:
            cyc = []
            cur = v
            while not seen[cur]:
                seen[cur] = True
                cyc.append(cur)
                cur = P.jump(cur, m)
            cycles.append(cyc)
    return ExplicitPerm(n, cycles)


# ----------------------------------------------------------------------------
# Segment-graph recovery from S plus compact exception list
# ----------------------------------------------------------------------------

class SegmentSolver:
    """Recover T-orbit distances/predecessors/successors from S and exceptions.

    exceptions: dict {x: T(x)} for the domain exception set E (T(x) != S(x)),
    where T agrees with S outside E and T is a permutation (so T(E) = S(E)).
    """

    def __init__(self, P, exceptions):
        self.P = P
        self.n = P.n
        self.exc = dict(exceptions)
        for x, y in self.exc.items():
            assert 0 <= x < self.n and 0 <= y < self.n
            assert y != P.succ(x), "listed exception is not a disagreement"
        starts = {P.succ(x) for x in self.exc}
        targets = set(self.exc.values())
        assert len(targets) == len(self.exc), "exception targets not distinct"
        assert targets == starts, "T(E) must equal S(E) for T to be a permutation"

        by_cycle = {}
        for x in self.exc:
            cid, pos, L = P.cycle_info(x)
            by_cycle.setdefault(cid, []).append(x)

        self.segments = []
        for cid in range(len(P.cycles)):
            L = P.cyc_len[cid]
            cyc = P.cycles[cid]
            if cid not in by_cycle:
                # untouched S-cycle: T = S on the whole cycle
                self.segments.append({
                    "cid": cid, "start": cyc[0], "end": None,
                    "length": L, "pos_start": 0, "cycle_len": L,
                })
                continue
            xs = by_cycle[cid]
            xs.sort(key=lambda x: P.pos[x])
            m = len(xs)
            for idx, x in enumerate(xs):
                nx = xs[(idx + 1) % m]
                d = P.dist(x, nx)
                length = d if d != 0 else L
                start = P.succ(x)
                assert P.jump(start, length - 1) == nx
                self.segments.append({
                    "cid": cid, "start": start, "end": nx,
                    "length": length, "pos_start": P.pos[start],
                    "cycle_len": L,
                })

        self.start_to_seg = {seg["start"]: i for i, seg in enumerate(self.segments)}
        assert len(self.start_to_seg) == len(self.segments)
        self.nextseg = [None] * len(self.segments)
        for i, seg in enumerate(self.segments):
            if seg["end"] is None:
                self.nextseg[i] = i
            else:
                y = self.exc[seg["end"]]
                assert y in self.start_to_seg, "exception target not a segment start"
                self.nextseg[i] = self.start_to_seg[y]
        assert sorted(self.nextseg) == list(range(len(self.segments)))
        self.seg_count = len(self.segments)

    def locate(self, v):
        cid, pos, L = self.P.cycle_info(v)
        for i, seg in enumerate(self.segments):
            if seg["cid"] != cid:
                continue
            off = (pos - seg["pos_start"]) % L
            if off < seg["length"]:
                return i, off
        raise RuntimeError("vertex not located in any segment")

    def succ_T(self, v):
        if v in self.exc:
            return self.exc[v]
        return self.P.succ(v)

    def pred_T(self, y):
        x = self.P.pred(y)
        if x not in self.exc:
            return x
        for e, t in self.exc.items():
            if t == y:
                return e
        raise RuntimeError("no predecessor for exception image")

    def dist_T(self, Pv, Qv):
        if Pv == Qv:
            return 0
        si, oi = self.locate(Pv)
        sj, oj = self.locate(Qv)
        if si == sj and oi <= oj:
            return oj - oi
        total = 0
        cur = si
        off = oi
        steps = 0
        while True:
            seg = self.segments[cur]
            total += seg["length"] - 1 - off  # steps to the segment end
            total += 1                        # cross the exception edge
            cur = self.nextseg[cur]
            off = 0
            steps += 1
            if cur == sj:
                total += oj
                if total >= self.n:
                    raise RuntimeError("orbit distance wrapped past n")
                return total
            if steps > self.seg_count + 1:
                raise RuntimeError("target unreachable: T has multiple cycles")


def verify_solver_all_vertices(solver, T, n, start=0):
    """Compare solver-based distances/succ/pred against full explicit T."""
    assert is_permutation(T, n)
    assert is_single_cycle(T), "planted T is not a single n-cycle"
    invT = [0] * n
    for x in range(n):
        invT[T[x]] = x
    pos = [None] * n
    cur = start
    for t in range(n):
        assert pos[cur] is None
        pos[cur] = t
        cur = T[cur]
    assert cur == start and all(p is not None for p in pos)
    checks = 0
    for v in range(n):
        assert solver.succ_T(v) == T[v]
        assert solver.pred_T(v) == invT[v]
        d = solver.dist_T(start, v)
        assert d == pos[v], "distance mismatch at %d: %r vs %r" % (v, d, pos[v])
        checks += 3
    return checks


# ----------------------------------------------------------------------------
# Planted positive controls
# ----------------------------------------------------------------------------

def plant_rotation_surgery(n, rng, r):
    """Plant T differing from rotation S=+1 at exactly r>=3 points.

    Cut S at exceptions x_0,...,x_{r-1} in S-orbit order; path Q_k runs from
    S(x_k) to x_{k+1}.  Re-connect paths by the r-cycle sigma(k)=k-1, which is
    different from the original cyclic order (k -> k+1) for every k when r>=3.
    """
    assert r >= 3
    P = rotation_perm(n, 1)
    xs = rng.sample(range(n), r)
    xs.sort(key=lambda x: P.pos[x])
    T = [P.succ(i) for i in range(n)]
    for k in range(r):
        end = xs[(k + 1) % r]
        sigma_k = (k - 1) % r
        T[end] = P.succ(xs[sigma_k])
    exc = {}
    for x in xs:
        assert T[x] != P.succ(x)
        exc[x] = T[x]
    return P, T, exc


def plant_product_surgery(n, rng, r):
    """S = product of r explicit cycles; splice them at one exception each."""
    base = n // r
    rem = n % r
    blocks = []
    off = 0
    for j in range(r):
        L = base + (1 if j < rem else 0)
        assert L >= 2
        blocks.append(list(range(off, off + L)))
        off += L
    P = ExplicitPerm(n, blocks)
    xs = [rng.choice(blk) for blk in blocks]
    T = [P.succ(i) for i in range(n)]
    for j in range(r):
        sigma_j = (j + 1) % r
        T[xs[j]] = P.succ(xs[sigma_j])
    exc = {}
    for x in xs:
        assert T[x] != P.succ(x)
        exc[x] = T[x]
    return P, T, exc


def power_with_exceptions(P, T, exc, m):
    """For T=S outside exc, construct T^m vs S^m exception list (size <= m|E|)."""
    n = len(T)
    invT = [0] * n
    T_m = [0] * n
    for x in range(n):
        invT[T[x]] = x
        y = x
        for _ in range(m):
            y = T[y]
        T_m[x] = y
    S_m = power_perm(P, m)
    cand = set(exc.keys())
    front = set(exc.keys())
    for _ in range(1, m):
        front = {invT[x] for x in front}  # T^{-j}(E)
        cand |= front
    assert len(cand) <= m * len(exc)
    E_m = {}
    for x in cand:
        y = T_m[x]
        if y != S_m.succ(x):
            E_m[x] = y
    # diagnostic: T^m agrees with S^m outside E_m everywhere
    for x in range(n):
        if x not in E_m:
            assert T_m[x] == S_m.succ(x)
    return S_m, T_m, E_m


def run_positive_control(P, T, exc, rng, target_ks, detailed=False):
    n = len(T)
    Sarr = P.as_array()
    r_meas = count_disagreement(T, Sarr)
    assert r_meas == len(exc)
    assert is_permutation(T, n) and is_single_cycle(T)
    solver = SegmentSolver(P, exc)
    all_checks = verify_solver_all_vertices(solver, T, n)

    encoding_seed = rng.randrange(n)
    x0 = encoding_seed
    phi = [0] * n
    cur = x0
    for j in range(n):
        phi[j] = cur
        cur = T[cur]
    assert cur == x0 and len(set(phi)) == n

    target_samples = []
    for k in target_ks:
        d = solver.dist_T(phi[0], phi[k])
        assert d == k % n
        assert solver.pred_T(phi[k]) == phi[(k - 1) % n]
        assert solver.succ_T(phi[(k - 1) % n]) == phi[k]
        if detailed:
            target_samples.append((k, d))

    gen_results = {}
    for m in (2, 5):
        S_m, T_m, E_m = power_with_exceptions(P, T, exc, m)
        solver_m = SegmentSolver(S_m, E_m)
        checks_m = verify_solver_all_vertices(solver_m, T_m, n)
        all_checks += checks_m
        for j in target_ks:
            # Q' = [j]G' with G' = mG lies at phi[(j*m) mod n]
            d = solver_m.dist_T(phi[0], phi[(j * m) % n])
            assert d == j % n
            assert solver_m.pred_T(phi[(j * m) % n]) == phi[((j - 1) * m) % n]
        gen_results[m] = len(E_m)

    return {
        "r_meas": r_meas,
        "r2": gen_results[2],
        "r5": gen_results[5],
        "checks": all_checks,
        "n_targets": len(target_ks),
        "encoding_x0": x0,
        "target_samples": target_samples,
    }


# ----------------------------------------------------------------------------
# Main study
# ----------------------------------------------------------------------------

def main():
    t0 = time.perf_counter()
    out = []

    def P(line=""):
        out.append(line)

    P("SPARSE PERMUTATION SURGERY TOY STUDY (Priority 10; restricted/special-curve track)")
    P("=" * 86)
    P("Command: python sparse_permutation_surgery_toy.py")
    P("Python: %s" % sys.version.replace("\n", " "))
    P("Platform: %s" % platform.platform())
    P("Seed: %d" % SEED)
    P("Fixtures: T101, T211, T1009 (ordinary prime-order curves over prime fields)")
    P("NOTE: all full orbit/point tables and full-scan disagreement counts are DIAGNOSTIC ONLY;")
    P("      constructing an exception set by scanning n points is disqualified. No O(n^(1/3)) claim.")
    P()
    P("[0] FIXTURES AND ORBIT CHECKS")
    fixture_data = {}
    for name, p, a, b, n, G, Qfix in FIXTURES:
        assert is_prime(p) and is_prime(n)
        assert (4 * a * a * a + 27 * b * b) % p != 0
        assert on_curve(G, p, a, b) and on_curve(Qfix, p, a, b)
        pts, index = build_orbit(p, a, b, n, G)
        kfix = index[Qfix]
        assert 0 < kfix < n
        cube = n ** (1.0 / 3.0)
        P("FIXTURE %-5s: p=%d a=%d b=%d n=%d (prime) G=%s Qfix=%s kfix=%d"
          % (name, p, a, b, n, G, Qfix, kfix))
        P("  n=#E(Fp) verified by full orbit [0..n-1]G distinct with [n]G=O, [kfix]G=Qfix;")
        P("  n^(1/3)=%.4f; n>p (n-p=%d) so no subset of Fp of size n can host X." % (cube, n - p))
        fixture_data[name] = {
            "p": p, "a": a, "b": b, "n": n, "G": G, "Qfix": Qfix, "kfix": kfix,
            "pts": pts, "index": index, "cube": cube,
        }
    P()

    # ------------------------------------------------------------------
    # [1] Clarification + natural rank encodings
    # ------------------------------------------------------------------
    P("[1] NATURAL COORDINATE RANK ENCODINGS: X=Z/n, S(i)=i+1 / i-1 / affine")
    P("-" * 86)
    P("CLARIFICATION (rank rotation vs scalar-like):")
    P("  S(i)=i+1 mod n on X=Z/n is an explicitly solvable rotation on rank addresses and")
    P("  uses no G.  For ANY bijection phi:E->Z/n, S is conjugate to T_G by construction")
    P("  (T=phi T_G phi^-1 is an n-cycle), and r=0 iff phi (up to one constant shift) is the")
    P("  scalar orbit ordering phi([j]G)=j, whose construction is the hidden DLP/orbit work.")
    P("  Thus 'coordinate rank -> Z/n, S=+1' is NOT scalar multiplication; it is a public")
    P("  coordinate ordering whose disagreement r with T_G is exactly what is measured.")
    P("  S(i)=-i or S(i)=alpha*i+beta mod n (alpha!=1) has a fixed point and shorter cycles;")
    P("  explicit orbit distance requires dlog in <alpha> subset (Z/n)^* (auxiliary order),")
    P("  charged below; here alpha=-1 (order 2) and alpha=primitive root (order n-1, Toy BSGS).")
    P("  CRT/mixed-radix: n is prime in all fixtures, so Z/n has no nontrivial CRT/product")
    P("  decomposition; product dynamics appears only in explicit product-of-cycles controls [4]")
    P("  (and ambient Fp^2 in [2]).")
    P()

    natural_summary = {}
    for name, p, a, b, n, G, Qfix in FIXTURES:
        fd = fixture_data[name]
        pts = fd["pts"]
        # S arrays
        S_plus = [(i + 1) % n for i in range(n)]
        S_minus = [(i - 1) % n for i in range(n)]
        S_neg = [(n - 1 - i) % n for i in range(n)]  # -i mod n
        g_prim = primitive_root_prime(n)
        assert mult_order(g_prim, n) == n - 1
        S_prim = [(g_prim * i) % n for i in range(n)]
        P("FIXTURE %-5s n=%d  primitive_root(alpha)=%d ord=%d  n^(1/3)=%.4f"
          % (name, n, g_prim, n - 1, fd["cube"]))
        P("  %-20s %10s %8s %10s %10s %10s %10s %10s"
          % ("ordering", "r(S=+1)", "r/n", "r(S=-1)", "r(aff_-1)", "r(aff_prim)", "r(+1,2G)", "r(+1,5G)"))
        rows = []
        for oname in ORDERINGS:
            keys = natural_keys(oname, pts, p, n)
            phi = phi_from_keys(keys, n)
            T1 = T_from_phi_shift(phi, 1, n)
            T2 = T_from_phi_shift(phi, 2, n)
            T5 = T_from_phi_shift(phi, 5, n)
            r_plus = count_disagreement(T1, S_plus)
            r_minus = count_disagreement(T1, S_minus)
            r_neg = count_disagreement(T1, S_neg)
            r_prim = count_disagreement(T1, S_prim)
            r_2g = count_disagreement(T2, S_plus)
            r_5g = count_disagreement(T5, S_plus)
            assert is_single_cycle(T1)
            P("  %-20s %10d %8.5f %10d %10d %10d %10d %10d"
              % (oname, r_plus, r_plus / n, r_minus, r_neg, r_prim, r_2g, r_5g))
            rows.append((oname, r_plus, r_minus, r_neg, r_prim, r_2g, r_5g))
        nat_ratios = [row[1] / n for row in rows]
        P("  Rows: S=+1 gives r in [%d,%d], r/n in [%.4f,%.4f], mean r/n=%.5f; "
          "natural all-linear (random n-cycle expectation r~n-1)."
          % (min(row[1] for row in rows), max(row[1] for row in rows),
             min(nat_ratios), max(nat_ratios), sum(nat_ratios) / len(nat_ratios)))
        for label, idx in (("S=-1", 2), ("S=aff_-1", 3), ("S=aff_prim", 4),
                           ("S=+1,2G", 5), ("S=+1,5G", 6)):
            vals = [row[idx] for row in rows]
            P("  %-12s across 7 orderings: min=%d max=%d mean=%d (mean r/n=%.5f)"
              % (label, min(vals), max(vals), round(sum(vals) / len(vals)),
                 (sum(vals) / len(vals)) / n))
        natural_summary[name] = rows
        P()

    # ------------------------------------------------------------------
    # [2] Ambient coordinate arithmetic dynamics (affine/translation)
    # ------------------------------------------------------------------
    P("[2] AMBIENT COORDINATE COMPRESSION + AFFINE/TRANSLATION DYNAMICS")
    P("-" * 86)
    P("n=p+O(sqrt p)>p for all fixtures, so X cannot be a size-n subset of Fp; ambient")
    P("domains used: Z/M with M=p^2+1 and Fp^2 (+ sentinel for O).  phi_amb is injective;")
    P("S is an explicit permutation of the ambient space, but does not preserve the curve")
    P("subset.  r counts P in E(Fp) with phi(P+G)!=S(phi(P)).  Matches are exceptions (rare).")
    P()
    ambient_summary = {}
    for name, p, a, b, n, G, Qfix in FIXTURES:
        fd = fixture_data[name]
        pts = fd["pts"]
        M = p * p + 1
        phi_z = [(x * p + y) if Pt is not None else (p * p)
                 for Pt in pts for (x, y) in ([Pt] if Pt is not None else [(0, 0)])]
        # verify injective encoding
        assert len(set(phi_z)) == n and all(0 <= v < M for v in phi_z)
        # finite affine points into Fp^2; O -> sentinel ('O',)
        phi_xy = [('O',) if Pt is None else Pt for Pt in pts]
        assert len(set(phi_xy)) == n

        def inv_mod(a, m):
            return pow(a % m, -1, m)

        # S on Z/M
        S_z = {
            "amb_ZM_add1": lambda z: (z + 1) % M,
            "amb_ZM_addp": lambda z: (z + p) % M,
            "amb_ZM_neg1": lambda z: (1 - z) % M,
        }
        # S on Fp^2 + sentinel
        def S_xy_shift_x(q):
            if q == ('O',):
                return ('O',)
            return ((q[0] + 1) % p, q[1])

        def S_xy_neg(q):
            if q == ('O',):
                return ('O',)
            return ((-q[0]) % p, (-q[1]) % p)

        P("FIXTURE %-5s p=%d n=%d ambient M=p^2+1=%d" % (name, p, n, M))
        P("  %-18s %10s %10s %10s" % ("S variant", "matches", "r", "r/n"))
        amb_rows = []
        for sname, Sfun in S_z.items():
            matches = 0
            for j in range(n):
                if phi_z[(j + 1) % n] == Sfun(phi_z[j]):
                    matches += 1
            r = n - matches
            P("  %-18s %10d %10d %10.5f" % (sname, matches, r, r / n))
            amb_rows.append((sname, matches, r))
        for sname, Sfun in (("amb_Fp2_shift_x", S_xy_shift_x), ("amb_Fp2_coord_neg", S_xy_neg)):
            matches = 0
            for j in range(n):
                if phi_xy[(j + 1) % n] == Sfun(phi_xy[j]):
                    matches += 1
            r = n - matches
            P("  %-18s %10d %10d %10.5f" % (sname, matches, r, r / n))
            amb_rows.append((sname, matches, r))
        ambient_summary[name] = amb_rows
        P()

    # ------------------------------------------------------------------
    # [3] Negative controls: random permutations / random cycles / random S
    # ------------------------------------------------------------------
    P("[3] NEGATIVE CONTROLS: random permutation/n-cycle vs rotation/random S")
    P("-" * 86)
    P("Uniform random permutation T: P(T(i)=S(i))=1/n => E[r]=n-n/n=n(1-1/n)=n-1.")
    P("Uniform random n-cycle T vs fixed n-cycle S: P(T(i)=S(i))=1/(n-1) => E[r]=n-n/(n-1).")
    P("The n/(n-1) vs 1 difference is the small cycle-conditioning term; both ~n(1-1/n).")
    P()
    for name, p, a, b, n, G, Qfix in FIXTURES:
        rng = random.Random(SEED + 1000 + n)
        S_plus = [(i + 1) % n for i in range(n)]
        S_minus = [(i - 1) % n for i in range(n)]
        stats = {}
        for cname in ("randperm_vs_rot+", "randncycle_vs_rot+", "randncycle_vs_rot-",
                      "randncycle_vs_randperm", "randncycle_vs_randncycle"):
            vals = []
            for _ in range(RANDOM_CONTROL_TRIALS):
                if cname == "randperm_vs_rot+":
                    T = list(range(n))
                    rng.shuffle(T)
                    vals.append(count_disagreement(T, S_plus))
                elif cname == "randncycle_vs_rot+":
                    T = random_ncycle(n, rng)
                    vals.append(count_disagreement(T, S_plus))
                elif cname == "randncycle_vs_rot-":
                    T = random_ncycle(n, rng)
                    vals.append(count_disagreement(T, S_minus))
                elif cname == "randncycle_vs_randperm":
                    T = random_ncycle(n, rng)
                    S = list(range(n))
                    rng.shuffle(S)
                    vals.append(count_disagreement(T, S))
                else:
                    T = random_ncycle(n, rng)
                    S = random_ncycle(n, rng)
                    vals.append(count_disagreement(T, S))
            m, sd = mean_sd(vals)
            stats[cname] = (m, sd, min(vals), max(vals))
        P("FIXTURE %-5s n=%d trials=%d" % (name, n, RANDOM_CONTROL_TRIALS))
        P("  %-27s %12s %9s %9s %9s %12s" % ("control", "mean r", "sd", "min", "max", "theory"))
        for cname, (m, sd, lo, hi) in stats.items():
            if cname in ("randperm_vs_rot+", "randncycle_vs_randperm"):
                th = n - 1.0
            else:
                th = n - n / (n - 1.0)
            P("  %-27s %12.3f %9.3f %9d %9d %12.3f" % (cname, m, sd, lo, hi, th))
            P("    mean r/n = %.5f" % (m / n))
        P()

    # ------------------------------------------------------------------
    # [4] Positive controls: planted surgery + segment-graph recovery
    # ------------------------------------------------------------------
    P("[4] POSITIVE CONTROLS: planted surgery under random conjugacy + recovery")
    P("-" * 86)
    P("Planted T is a single n-cycle agreeing with explicit S except at r stated exceptions.")
    P("Rotation S=+1 (single n-cycle): r=3,4,8 planted via path cycle sigma(k)=k-1.")
    P("  r=2 is IMPOSSIBLE between two n-cycles on the same domain: if T and S agree")
    P("  outside {x1,x2}, then T*S^{-1} is a transposition (odd) while sign(T)=sign(S)")
    P("  for two n-cycles; direct swap-successor check below gives 0 single cycles.")
    P("Product S (2 or 4 disjoint explicit cycles): r=2 and r=4 planted by splicing all")
    P("  S-cycles with a single r-cycle path permutation; this realizes the r=2 case.")
    P("Random conjugacy encoding: x0 random, phi([j]G)=T^j(x0) (n-cycle -> bijection).")
    P("  phi is a planted/control encoding (not a cheap coordinate encoding): it uses the")
    P("  planted cycle to build the orbit table, so it is a recovery test only.")
    P("Generator change mG: T_{mG}=T^m vs S^m; exception set E_m subset Union_{j<m} T^{-j}(E),")
    P("  |E_m|<=m r, constructible from E and T^{-1} without scanning n points.")
    P()

    # r=2 impossibility check for n-cycle rotation S (direct full diagnostic check)
    for name, p, a, b, n, G, Qfix in FIXTURES[:1]:
        S_plus = [(i + 1) % n for i in range(n)]
        single = 0
        total = 0
        for i in range(n):
            for j in range(i + 1, n):
                T = list(S_plus)
                T[i], T[j] = S_plus[j], S_plus[i]  # swap successors of i,j
                total += 1
                if is_single_cycle(T):
                    single += 1
        P("r=2 n-cycle check on T101 (n=107): all %d successor transpositions of S=+1"
          " yield single n-cycles: %d (expected 0)." % (total, single))
    P()

    positive_total_checks = 0
    positive_rows = 0
    all_targets_pass = True
    detailed_printed = False
    for name, p, a, b, n, G, Qfix in FIXTURES:
        fd = fixture_data[name]
        cube = fd["cube"]
        kfix = fd["kfix"]
        target_ks = sorted(set([1, 2, 3, int(math.floor(0.271 * n)),
                                int(math.floor(0.381 * n)), kfix, n - 1]))
        target_ks = [k for k in target_ks if 0 < k < n]
        P("FIXTURE %-5s n=%d n^(1/3)=%.4f target k set=%s" % (name, n, cube, target_ks))
        P("  %-25s %8s %9s %9s %8s %8s %7s %10s %10s"
          % ("control", "r_plant", "r_meas", "r_gen2G", "r_gen5G", "single", "1cyc", "vertexOK", "targetOK"))
        for spec_idx, (cname, kind, r_plant) in enumerate(POSITIVE_SPECS):
            for trial in range(PLANTING_TRIALS):
                rng = random.Random(SEED + 10000 * (spec_idx + 1) + 100 * trial + n)
                if kind == "rot":
                    P_perm, T, exc = plant_rotation_surgery(n, rng, r_plant)
                else:
                    P_perm, T, exc = plant_product_surgery(n, rng, r_plant)
                assert len(exc) == r_plant
                assert is_permutation(T, n) and is_single_cycle(T)
                assert count_disagreement(T, P_perm.as_array()) == r_plant
                res = run_positive_control(P_perm, T, exc, rng, target_ks,
                                           detailed=(not detailed_printed and name == "T211"
                                                     and cname == "rotation_surgery_r4"
                                                     and trial == 0))
                if res["target_samples"]:
                    detailed_printed = True
                    P("  DETAIL sample %s trial %d encoding x0=%d: recovered k list=%s"
                      % (cname, trial, res["encoding_x0"], res["target_samples"]))
                P("  %-25s %8d %9d %9d %9d %8s %7s %10d %10s"
                  % ("%s.t%d" % (cname, trial), r_plant, res["r_meas"], res["r2"], res["r5"],
                     "True", "True", res["checks"], "PASS(%d)" % res["n_targets"]))
                positive_total_checks += res["checks"]
                positive_rows += 1
        # r=2 impossible viability note per fixture (for rotation S)
        P("  planted rows all PASS; product r=2 realizes the 2-exception splice on two S-cycles.")
        P()

    P("Positive-control aggregate: %d planted rows, %d explicit solver checks (succ/pred/dist)"
      % (positive_rows, positive_total_checks))
    P("  all verify solver.dist_T/dist_Tm against full planted T/T^m for every vertex,")
    P("  and target labels, target positions, and generator changes 2G,5G all PASS.")
    P("  This validates the recovery mechanism GIVEN exceptions; it is NOT admissible C_phi.")
    P()

    # ------------------------------------------------------------------
    # [5] Diagnostics: full-scan cost / admissibility reminder, budget table
    # ------------------------------------------------------------------
    P("[5] BUDGET CHECKS (r <= n^(1/3+o(1)) cheap construction requirement)")
    P("-" * 86)
    P("For each fixture, compare measured natural r and planted r to n^(1/3).")
    for name, p, a, b, n, G, Qfix in FIXTURES:
        cube = fixture_data[name]["cube"]
        rows = natural_summary[name]
        rmin = min(row[1] for row in rows)
        rmax = max(row[1] for row in rows)
        P("  %-5s n=%4d n^(1/3)=%7.3f  natural S=+1 r in [%4d,%4d] = [%.1fx, %.1fx] of n^(1/3)"
          % (name, n, cube, rmin, rmax, rmin / cube, rmax / cube))
    P("  Planted positive r: r=2,3,4,8 (within T1009 budget n^(1/3)=10.04; r=8 > T101 cube=4.75")
    P("  and > T211 cube=6.10, illustrating small-r validation only, not a parameter claim).")
    P("  Random controls: r ~ n(1-1/n), matching natural coordinate encodings.")
    P()
    P("STOPPING RULE (Priority 10): natural coordinate/rank/ambient encodings show linear")
    P("disagreement r = Theta(n) (r/n in [%.4f, %.4f] for all 21 natural ordering rows at G;"
      % (min(min(row[1] / fixture_data[nm]["n"] for row in natural_summary[nm]) for nm in natural_summary),
         max(max(row[1] / fixture_data[nm]["n"] for row in natural_summary[nm]) for nm in natural_summary)))
    P("affine/ambient variants likewise linear); their exception endpoints would require")
    P("scanning/sorting n points (inadmissible), and no cheap rank/select or exception")
    P("description is supplied.  Hidden conjugacy/indexing is the only r=0 construction.")
    P("=> STOP triggered: linear disagreement + inaccessible exception endpoints + hidden conjugacy.")
    P("No O(n^(1/3)) claim. Restricted/special-curve track only.")
    P()
    elapsed = time.perf_counter() - t0
    P("Runtime (internal wall clock): %.3f s" % elapsed)
    P("Output lines: %d" % (len(out) + 2))

    text = "\n".join(out) + "\n"
    # On Windows avoid Unicode issues in output redirection: pure ASCII here.
    sys.stdout.write(text)


if __name__ == "__main__":
    main()
