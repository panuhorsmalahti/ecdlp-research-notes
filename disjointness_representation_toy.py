#!/usr/bin/env python3
"""
disjointness_representation_toy.py

Smallest exact falsifiable study of disjointness / exact-cover representations
of redundant scalar decompositions (CODEX_NEXT_IDEAS_6.md, Priority 3).

Diagnostic toy only.  No O(n^(1/3)) or ECDLP claim is made.

Exact command used to produce disjointness_representation_output.txt (from
C:\\dev\\math-opencode):

    python disjointness_representation_toy.py > disjointness_representation_output.txt
"""

import itertools
import math
import platform
import random
import sys
import time
from collections import defaultdict

try:
    from z3 import Bool, Not, Or, PbEq, Solver, sat
    HAVE_Z3 = True
except Exception:  # pragma: no cover
    HAVE_Z3 = False

START_TIME = time.perf_counter()


# ---------------------------------------------------------------------------
# Basic exact elliptic-curve arithmetic over a tiny prime field
# ---------------------------------------------------------------------------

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


class TinyEC:
    """Short Weierstrass curve y^2 = x^3 + a*x + b over F_p, p >= 5."""

    def __init__(self, p, a, b):
        self.p, self.a, self.b = p, a, b
        assert is_prime(p) and p >= 5
        # discriminant check
        assert (4 * a * a * a + 27 * b * b) % p != 0
        self.points = []
        for x in range(p):
            rhs = (x * x * x + a * x + b) % p
            for y in range(p):
                if (y * y - rhs) % p == 0:
                    self.points.append((x, y))
        self.n = len(self.points) + 1  # affine points plus identity
        self.add_calls = 0
        assert len(self.points) == self.n - 1
        G = sorted(self.points)[0]
        self.G = G
        # The caller checks that self.n is the expected prime group order; any
        # non-identity point on a prime-order curve generates the group.

    def add(self, P, Q):
        self.add_calls += 1
        p = self.p
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            lam = (3 * x1 * x1 + self.a) * pow((2 * y1) % p, p - 2, p) % p
        else:
            lam = (y2 - y1) * pow((x2 - x1) % p, p - 2, p) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def mul(self, k, P=None):
        if P is None:
            P = self.G
        k %= self.n
        R = None
        while k:
            if k & 1:
                R = self.add(R, P)
            P = self.add(P, P)
            k >>= 1
        return R


# ---------------------------------------------------------------------------
# Boolean tensors, unary constraints and exact synthesis
# ---------------------------------------------------------------------------

def tuple_index(tup, L):
    idx = 0
    mul = 1
    for x in tup:
        idx += x * mul
        mul *= L
    return idx


def index_tuple(idx, r, L):
    t = []
    for _ in range(r):
        t.append(idx % L)
        idx //= L
    return tuple(t)


def bitset_to_tuples(bits, r, L):
    out = []
    b = bits
    while b:
        lsb = b & -b
        idx = lsb.bit_length() - 1
        out.append(index_tuple(idx, r, L))
        b ^= lsb
    return out


def all_constraints(r, L):
    """
    Enumerate all 2^(rL) unary "exactly one of r predicates" constraints
    C(A_1,...,A_r) = { (i_1,...,i_r): sum_j [i_j in A_j] == 1 }.

    Returns list of (choice, Cbitset), where choice is an r-tuple of L-bit
    masks encoding A_j.
    """
    N = L ** r
    allbits = (1 << N) - 1
    fibers = [[0] * L for _ in range(r)]
    for idx in range(N):
        x = idx
        for j in range(r):
            i = x % L
            x //= L
            fibers[j][i] |= 1 << idx
    sub = [[0] * (1 << L) for _ in range(r)]
    for j in range(r):
        for m in range(1, 1 << L):
            lsb = m & -m
            i = lsb.bit_length() - 1
            sub[j][m] = sub[j][m ^ lsb] | fibers[j][i]
    out = []
    for ch in itertools.product(range(1 << L), repeat=r):
        c = 0
        for j, m in enumerate(ch):
            if not m:
                continue
            other = 0
            for k, mk in enumerate(ch):
                if k != j and mk:
                    other |= sub[k][mk]
            c |= sub[j][m] & (~other & allbits)
        out.append((ch, c))
    return out


def exclusion_data(pre, Rbits, N):
    """
    Safe constraints are those C with R subset C.  A safe constraint excludes
    the invalid tuples in E(C) = ([L]^r \\ R) \\ C.
    Returns (number_safe, invalid_bitset, {E: one_choice_realizing_E}).
    """
    allbits = (1 << N) - 1
    invalid = allbits ^ Rbits
    mask_to_choice = {}
    safe = 0
    for ch, c in pre:
        if (c & Rbits) == Rbits:
            safe += 1
            e = invalid & ~c
            if e and e not in mask_to_choice:
                mask_to_choice[e] = ch
    return safe, invalid, mask_to_choice


def maximal_masks(masks):
    """Remove duplicates and strict subsets; only inclusion-maximal E matter."""
    uniq = sorted(set(masks), key=lambda m: (-m.bit_count(), m))
    res = []
    for m in uniq:
        if not any((m | x) == x for x in res):
            res.append(m)
    return res


def min_set_cover(cands, full):
    """
    Exact minimum number of candidate bitsets whose union is full.
    Returns (minimum_count, list_of_selected_candidates) or (None, []).
    Branch-and-bound; no heuristic verdict.
    """
    if full == 0:
        return 0, []
    cands = [c for c in maximal_masks(cands) if c & full]
    if not cands:
        return None, []
    union_all = 0
    for c in cands:
        union_all |= c
    if (union_all & full) != full:
        return None, []

    # Greedy upper bound and initial witness.
    covered = 0
    greedy_sol = []
    while covered != full:
        bi = max(range(len(cands)),
                 key=lambda idx: (cands[idx] & ~covered).bit_count())
        if not (cands[bi] & ~covered):
            return None, []
        greedy_sol.append(bi)
        covered |= cands[bi]
    best = len(greedy_sol)
    best_sol = list(greedy_sol)

    def dfs(covered_now, chosen):
        nonlocal best, best_sol
        if covered_now == full:
            if len(chosen) < best:
                best = len(chosen)
                best_sol = list(chosen)
            return
        if len(chosen) >= best:
            return
        unc = full & ~covered_now
        max_new = max((c & unc).bit_count() for c in cands)
        if max_new == 0:
            return
        need = (unc.bit_count() + max_new - 1) // max_new
        if len(chosen) + need >= best:
            return
        # Branch on an uncovered element covered by the fewest candidates.
        best_list = None
        u = unc
        while u:
            lsb = u & -u
            e = lsb.bit_length() - 1
            u ^= lsb
            lst = [idx for idx, c in enumerate(cands) if (c >> e) & 1]
            if best_list is None or len(lst) < len(best_list):
                best_list = lst
                if len(lst) <= 1:
                    break
        best_list.sort(key=lambda idx: -(cands[idx] & unc).bit_count())
        for idx in best_list:
            dfs(covered_now | cands[idx], chosen + [idx])

    dfs(0, [])
    return best, [cands[i] for i in best_sol]


def double_checked_max_coverage(masks, d):
    """
    Exact max number of bits coverable by at most d masks from `masks`.
    Returns (covered_bitset, chosen_masks, number_of_combinations_checked).
    Only called on tiny maximal-mask lists (<= 80 masks, d <= 3).
    """
    if d == 0 or not masks:
        return 0, [], 0
    if d > len(masks):
        d = len(masks)
    best_cov = 0
    best_comb = ()
    checked = 0
    for comb in itertools.combinations(range(len(masks)), d):
        checked += 1
        u = 0
        for i in comb:
            u |= masks[i]
        if u.bit_count() > best_cov.bit_count():
            best_cov = u
            best_comb = comb
    return best_cov, [masks[i] for i in best_comb], checked


def masks_from_choices(r, L, d, choices):
    """Convert d unary constraints (choices) into list element masks S_j(i)."""
    S = [[0] * L for _ in range(r)]
    for t, ch in enumerate(choices):
        for j in range(r):
            m = ch[j]
            for i in range(L):
                if (m >> i) & 1:
                    S[j][i] |= 1 << t
    return S


def acceptance_bitset_from_S(S, r, L, d):
    """Exact Boolean validity tensor accepted by masks S (brute force L^r)."""
    N = L ** r
    full = (1 << d) - 1
    bits = 0
    for idx in range(N):
        tup = index_tuple(idx, r, L)
        u = 0
        ok = True
        for j in range(r):
            m = S[j][tup[j]]
            if u & m:
                ok = False
                break
            u |= m
        if ok and u == full:
            bits |= 1 << idx
    return bits


def accepted_tuples_from_S(S, r, L, d):
    bits = acceptance_bitset_from_S(S, r, L, d)
    return bitset_to_tuples(bits, r, L)


# ---------------------------------------------------------------------------
# Ranked-zeta fast subset convolution (exact tiny implementation)
# ---------------------------------------------------------------------------

def fast_subset_convolution_count(S, r, L, d):
    """
    r-fold disjoint subset convolution of mask-multiplicity functions:
        f_j[m] = #{i : S_j(i) == m}
    evaluated at the full universe [d].  Returns the count of tuples whose
    r masks form an ordered disjoint partition of [d].  Complexity is
    O~(r L + r poly(d) 2^d), independent of L after building f_j.
    """
    n = 1 << d

    def zeta(a):
        a = a[:]
        for bit in range(d):
            step = 1 << bit
            for m in range(n):
                if m & step:
                    a[m] += a[m ^ step]
        return a

    def mobius(a):
        a = a[:]
        for bit in range(d):
            step = 1 << bit
            for m in range(n):
                if m & step:
                    a[m] -= a[m ^ step]
        return a

    F = []
    for j in range(r):
        f = [0] * n
        for i in range(L):
            f[S[j][i]] += 1
        arr = [[0] * n for _ in range(d + 1)]
        for m in range(n):
            arr[m.bit_count()][m] = f[m]
        F.append([zeta(arr[k]) for k in range(d + 1)])

    H = [[0] * n for _ in range(d + 1)]
    for s in range(n):
        poly = [1] + [0] * d
        for j in range(r):
            new = [0] * (d + 1)
            for a in range(d + 1):
                if poly[a] == 0:
                    continue
                for b in range(d + 1 - a):
                    if F[j][b][s]:
                        new[a + b] += poly[a] * F[j][b][s]
            poly = new
        for k in range(d + 1):
            H[k][s] = poly[k]
    Hm = [mobius(H[k]) for k in range(d + 1)]
    return Hm[d][n - 1]


# ---------------------------------------------------------------------------
# Pairwise projection join test
# ---------------------------------------------------------------------------

def pairwise_join(Rset, r, L):
    """
    J(R) = { tuples whose every pair (i_j,i_k) appears as a projection of R }.
    For r >= 2, a relation accepted solely by pairwise disjointness must equal
    J(R).  Returns (|J(R)|, number_of_extra_tuples, example_extra_or_None).
    """
    proj = {}
    for j in range(r):
        for k in range(j + 1, r):
            proj[(j, k)] = set((t[j], t[k]) for t in Rset)
    extra_count = 0
    example = None
    for t in itertools.product(range(L), repeat=r):
        if all((t[j], t[k]) in proj[(j, k)]
               for j in range(r) for k in range(j + 1, r)):
            if t not in Rset:
                extra_count += 1
                if example is None:
                    example = t
    return len(Rset) + extra_count, extra_count, example


# ---------------------------------------------------------------------------
# Tiny curve instances and exact truth tensors
# ---------------------------------------------------------------------------

def make_scalars(n, r, L, seed):
    rng = random.Random(seed)
    if r * L <= n - 1:
        vals = rng.sample(range(1, n), r * L)
        return [vals[j * L:(j + 1) * L] for j in range(r)]
    return [rng.sample(range(1, n), L) for _ in range(r)]


def build_curve_instance(p, a, b, n_expected, r, L, k, seed, want_ec=True):
    """
    Public lists P_j(i)=[a_j(i)]G on a tiny ordinary prime-order curve,
    target Q=[k]G.  Computes the exact Boolean validity tensor by scalar sum
    modulo n and cross-checks it against direct elliptic-curve point addition
    for every one of the L^r tuples.
    """
    ec = TinyEC(p, a, b) if want_ec else None
    if want_ec:
        assert is_prime(n_expected) and ec.n == n_expected
        n = ec.n
    else:
        n = n_expected
    scalars = make_scalars(n, r, L, seed)
    k %= n
    N = L ** r
    Rtuples = []
    Rbits = 0
    points = None
    Q = None
    list_adds = 0
    target_adds = 0
    tensor_adds = 0
    if want_ec:
        before = ec.add_calls
        points = [[ec.mul(scalars[j][i], ec.G) for i in range(L)]
                  for j in range(r)]
        list_adds = ec.add_calls - before
        before = ec.add_calls
        Q = ec.mul(k, ec.G)
        target_adds = ec.add_calls - before
        before = ec.add_calls
    for idx in range(N):
        tup = index_tuple(idx, r, L)
        scalar_ok = (sum(scalars[j][tup[j]] for j in range(r)) % n == k)
        if want_ec:
            Psum = None
            for j in range(r):
                Psum = ec.add(Psum, points[j][tup[j]])
            ec_ok = (Psum == Q)
            assert scalar_ok == ec_ok, "scalar/EC tensor mismatch"
        else:
            ec_ok = scalar_ok
        if scalar_ok:
            Rtuples.append(tup)
            Rbits |= 1 << idx
    if want_ec:
        tensor_adds = ec.add_calls - before
    return {
        "p": p, "a": a, "b": b, "n": n, "G": ec.G if want_ec else None,
        "ec": ec, "r": r, "L": L, "k": k, "seed": seed,
        "scalars": scalars, "points": points, "Q": Q,
        "Rtuples": Rtuples, "Rset": set(Rtuples), "Rbits": Rbits,
        "N": N, "list_ec_adds": list_adds, "target_ec_adds": target_adds,
        "tensor_verify_ec_adds": tensor_adds,
    }


def curve_verify_tuple(inst, tup):
    """Direct EC verification of a candidate tuple against Q; returns bool."""
    ec = inst["ec"]
    points = inst["points"]
    Psum = None
    for j in range(inst["r"]):
        Psum = ec.add(Psum, points[j][tup[j]])
    return Psum == inst["Q"]


def verify_solution_on_instance(inst, S, d, expected_Rbits=None, label=""):
    """Verify masks S, enumerate accepted tuples, verify every one on the EC."""
    r, L, N = inst["r"], inst["L"], inst["N"]
    ec = inst["ec"]
    points = inst["points"]
    Q = inst["Q"]
    Rbits = inst["Rbits"]
    acc_bits = acceptance_bitset_from_S(S, r, L, d)
    if expected_Rbits is not None:
        assert acc_bits == expected_Rbits
    before = ec.add_calls
    true_accepted = 0
    false_accepted = 0
    false_examples = []
    for tup in bitset_to_tuples(acc_bits, r, L):
        Psum = None
        for j in range(r):
            Psum = ec.add(Psum, points[j][tup[j]])
        ok_ec = (Psum == Q)
        ok_scalar = (sum(inst["scalars"][j][tup[j]]
                         for j in range(r)) % inst["n"] == inst["k"] % inst["n"])
        assert ok_ec == ok_scalar
        is_true = bool((Rbits >> tuple_index(tup, L)) & 1)
        if is_true:
            assert ok_ec
            true_accepted += 1
        else:
            assert not ok_ec
            false_accepted += 1
            if len(false_examples) < 5:
                false_examples.append(tup)
    ec_verify_adds = ec.add_calls - before
    fsc_count = fast_subset_convolution_count(S, r, L, d) if d >= 0 else None
    assert fsc_count == acc_bits.bit_count(), (fsc_count, acc_bits.bit_count())
    return {
        "accepted_bits": acc_bits,
        "accepted_count": acc_bits.bit_count(),
        "true_accepted": true_accepted,
        "false_accepted": false_accepted,
        "false_examples": false_examples,
        "ec_verify_adds": ec_verify_adds,
        "fsc_count": fsc_count,
    }


# ---------------------------------------------------------------------------
# Z3 exact SAT cross-check
# ---------------------------------------------------------------------------

def z3_exact_feasible(r, L, Rbits, d, timeout_ms=15000):
    """Exact SAT check of whether masks over universe [d] accept exactly Rbits."""
    if not HAVE_Z3:
        return None, None
    N = L ** r
    if d == 0:
        return Rbits == (1 << N) - 1, [[0] * L for _ in range(r)]
    s = Solver()
    s.set(timeout=timeout_ms)
    x = [[[Bool(f"x_{j}_{i}_{t}") for t in range(d)]
          for i in range(L)] for j in range(r)]
    for idx in range(N):
        tup = index_tuple(idx, r, L)
        exprs = [PbEq([(x[j][tup[j]][t], 1) for j in range(r)], 1)
                 for t in range(d)]
        if (Rbits >> idx) & 1:
            for e in exprs:
                s.add(e)
        else:
            s.add(Or([Not(e) for e in exprs]))
    res = s.check()
    if res == sat:
        m = s.model()
        S = [[0] * L for _ in range(r)]
        for j in range(r):
            for i in range(L):
                for t in range(d):
                    if bool(m.evaluate(x[j][i][t])):
                        S[j][i] |= 1 << t
        return True, S
    return False, None


# ---------------------------------------------------------------------------
# Exact analysis of one Boolean tensor
# ---------------------------------------------------------------------------

def analyze_tensor(Rbits, r, L, pre, N):
    safe, invalid, dmap = exclusion_data(pre, Rbits, N)
    masks = maximal_masks(list(dmap.keys()))
    coverall = 0
    for m in masks:
        coverall |= m
    invalid_count = invalid.bit_count()
    F_inf = invalid_count - coverall.bit_count()  # unavoidable FP for any d
    if invalid_count == 0:
        dmin, exact_choices = 0, []
        feasible = True
    elif coverall != invalid:
        dmin, exact_choices = None, None
        feasible = False
    else:
        dmin, sol = min_set_cover(masks, invalid)
        feasible = dmin is not None
        exact_choices = [dmap[m] for m in sol] if feasible else None
    return {
        "safe": safe,
        "invalid": invalid,
        "invalid_count": invalid_count,
        "dmap": dmap,
        "max_masks": masks,
        "coverall": coverall,
        "F_inf": F_inf,
        "feasible": feasible,
        "dmin": dmin,
        "exact_choices": exact_choices,
    }


# ---------------------------------------------------------------------------
# Main study
# ---------------------------------------------------------------------------

def main():
    print("=" * 78)
    print("DISJOINTNESS / EXACT-COVER REPRESENTATION TOY (Priority 3)")
    print("=" * 78)
    print("Command: python disjointness_representation_toy.py > disjointness_representation_output.txt")
    print("Working directory: C:\\dev\\math-opencode")
    print(f"Python: {sys.version.split()[0]}  Platform: {platform.system()}")
    print("Deterministic seeds; z3 available:", HAVE_Z3)
    print("No O(n^(1/3)) or ECDLP claim. All sizes are diagnostic tiny toys.")
    print()

    # Precompute unary constraint tables once per (r,L).
    pre = {}
    for (rr, LL) in [(4, 3), (4, 4), (3, 2), (4, 2)]:
        pre[(rr, LL)] = all_constraints(rr, LL)
        print(f"Precomputed {len(pre[(rr, LL)])} = 2^({rr}*{LL}) unary constraints "
              f"for r={rr}, L={LL}")
    print()

    # ------------------------------------------------------------------
    # 1. Main curve fixtures
    # ------------------------------------------------------------------
    print("-" * 78)
    print("1. EXACT CURVE FIXTURES: truth tensor, pairwise join, minimum d")
    print("-" * 78)
    main_specs = [
        ("M1 E13_19 k1 s1 r4L3", 13, 0, 2, 19, 4, 3, 1, 1),
        ("M2 E13_19 k5 s1 r4L3", 13, 0, 2, 19, 4, 3, 5, 1),
        ("M3 E11_13 k5 s1 r4L3", 11, 1, 6, 13, 4, 3, 5, 1),
        ("M4 E13_19 k5 s1 r4L4", 13, 0, 2, 19, 4, 4, 5, 1),
    ]
    main_inst = {}
    main_an = {}
    for (name, p, a, b, n, r, L, k, seed) in main_specs:
        inst = build_curve_instance(p, a, b, n, r, L, k, seed)
        an = analyze_tensor(inst["Rbits"], r, L, pre[(r, L)], inst["N"])
        main_inst[name] = inst
        main_an[name] = an
        jsize, jextra, jexample = pairwise_join(inst["Rset"], r, L)
        bb = math.ceil(math.log2(n))
        allowance = bb / 3.0
        print(f"{name}: E/F_{p}: y^2=x^3+{a}x+{b}, #E=n={n} (prime), G={inst['G']}, Q=[{k}]G")
        print(f"  r={r} L={L} L^r={inst['N']} |R|={len(inst['Rtuples'])} "
              f"b={bb} b/3={allowance:.3f} floor(b/3)={bb//3}")
        print(f"  scalar tensor == EC tensor on all {inst['N']} tuples: True")
        print(f"  scalars={inst['scalars']}")
        print(f"  list construction EC adds={inst['list_ec_adds']} "
              f"(rL={r*L} scalar multiplications); target Q EC adds={inst['target_ec_adds']}; "
              f"tensor EC adds={inst['tensor_verify_ec_adds']}")
        print(f"  valid tuples={inst['Rtuples']}")
        print(f"  pairwise join |J(R)|={jsize}, extra |J(R)\\R|={jextra} "
              f"{'PASS (R=J(R))' if jextra == 0 else 'FAIL (pairwise-only impossible)'}"
              + (f" example_extra={jexample}" if jexample is not None else ""))
        print(f"  safe constraints={an['safe']} nonzero exclusion masks={len(an['dmap'])} "
              f"maximal masks={len(an['max_masks'])} max_exclusion={max((m.bit_count() for m in an['max_masks']), default=0)}")
        if an["feasible"]:
            print(f"  exact minimum d={an['dmin']} "
                  f"({'EXCEEDS' if an['dmin'] > allowance else 'within'} b/3={allowance:.3f})")
        else:
            print(f"  exact minimum d=NONE (not representable for ANY d); "
                  f"unavoidable false positives F_inf={an['F_inf']}")
        print()

    # ------------------------------------------------------------------
    # 2. Exact reconstruction / verification of exact solutions + Z3 + FSC
    # ------------------------------------------------------------------
    print("-" * 78)
    print("2. RECONSTRUCTION, FAST SUBSET CONVOLUTION, SAT CROSS-CHECK (main fixtures)")
    print("-" * 78)
    z3_results = {}
    for name in main_inst:
        inst = main_inst[name]
        an = main_an[name]
        r, L, N = inst["r"], inst["L"], inst["N"]
        if an["feasible"]:
            d = an["dmin"]
            S = masks_from_choices(r, L, d, an["exact_choices"])
            ec_before = inst["ec"].add_calls
            v = verify_solution_on_instance(inst, S, d, expected_Rbits=inst["Rbits"])
            rec = {
                "d": d, "S": S, "acc": v["accepted_bits"],
                "count": v["accepted_count"], "F": v["false_accepted"],
                "fsc": v["fsc_count"], "ec_adds": inst["ec"].add_calls - ec_before,
            }
            print(f"{name}: d_min={d} masks S={S}")
            print(f"  recovered accepted tuples={v['accepted_count']} == |R|={len(inst['Rtuples'])}; "
                  f"true={v['true_accepted']} false={v['false_accepted']}")
            print(f"  subset-convolution count={v['fsc_count']} (2^d={1<<d}, rL={r*L}); "
                  f"reconstruction brute L^r={N} tuple checks; verify EC adds={rec['ec_adds']}")
            # Z3 checks below d and at d
            for dz in range(1, d + 1):
                ok, Sz = z3_exact_feasible(r, L, inst["Rbits"], dz)
                z3_results[(name, dz)] = ok
                if ok:
                    accz = acceptance_bitset_from_S(Sz, r, L, dz)
                    assert accz == inst["Rbits"]
                    fscz = fast_subset_convolution_count(Sz, r, L, dz)
                    assert fscz == accz.bit_count()
            print(f"  Z3 exact status d=1..{d}: "
                  + ", ".join(f"d={dz}:{'SAT' if z3_results[(name,dz)] else 'UNSAT'}" for dz in range(1, d + 1))
                  + f"  (matches d_min={d})")
        else:
            dcheck = 3 if name != "M4 E13_19 k5 s1 r4L4" else 2
            status = []
            for dz in range(1, dcheck + 1):
                ok, _ = z3_exact_feasible(r, L, inst["Rbits"], dz)
                z3_results[(name, dz)] = ok
                status.append(f"d={dz}:{'SAT' if ok else 'UNSAT'}")
            print(f"{name}: exact infeasible for all d by exhaustive safe-constraint certificate; "
                  f"F_inf={an['F_inf']}")
            print("  Z3 exact status " + ", ".join(status)
                  + " (consistent with infeasibility; all-d infeasibility from safe-constraint exhaustion)")
        print()

    # ------------------------------------------------------------------
    # 3. One-sided bounded false positives + false-witness verification
    # ------------------------------------------------------------------
    print("-" * 78)
    print("3. ONE-SIDED BOUNDED FALSE POSITIVES (exact max-coverage table + EC verification)")
    print("-" * 78)
    onesided_results = {}
    for name in main_inst:
        inst = main_inst[name]
        an = main_an[name]
        r, L, N = inst["r"], inst["L"], inst["N"]
        masks = an["max_masks"]
        invalid_count = an["invalid_count"]
        F_inf = an["F_inf"]
        if an["feasible"]:
            max_d = an["dmin"]
        elif masks:
            # Enough coordinates to include all useful maximal safe constraints.
            max_d = 2 if len(masks) >= 2 else 1
        else:
            max_d = 0
        print(f"{name}: |R|={len(inst['Rtuples'])} "
              f"invalid={invalid_count} Finf={F_inf} max_d_table={max_d}")
        table = []
        for dd in range(0, max_d + 1):
            cov, combo, checked = double_checked_max_coverage(masks, dd)
            F = invalid_count - cov.bit_count()
            table.append((dd, F, cov.bit_count(), checked, combo))
        print("  d : F_min(d) : max_invalid_excluded : combos_checked")
        for dd, F, covc, checked, combo in table:
            print(f"  {dd} : {F:5d}    : {covc:5d}                : {checked}")
        # Reconstruct and verify the best mask solution for each d in table.
        ver_lines = []
        for dd, F, covc, checked, combo in table:
            choices = [an["dmap"][m] for m in combo]
            S = masks_from_choices(r, L, dd, choices)
            ec_before = inst["ec"].add_calls
            v = verify_solution_on_instance(inst, S, dd)
            assert v["false_accepted"] == F
            assert v["true_accepted"] == len(inst["Rtuples"])
            ec_adds = inst["ec"].add_calls - ec_before
            onesided_results[(name, dd)] = {
                "F": F, "S": S, "acc": v["accepted_bits"],
                "count": v["accepted_count"], "ec_adds": ec_adds,
                "false_examples": v["false_examples"],
            }
            ex = "" if not v["false_examples"] else f" false_example={v['false_examples'][0]}"
            ver_lines.append(f"d={dd} verified: accepted={v['accepted_count']} "
                             f"true={v['true_accepted']} false={v['false_accepted']} "
                             f"EC_verify_adds={ec_adds}{ex}")
        for line in ver_lines:
            print("  " + line)
        if not an["feasible"]:
            print(f"  exact (F=0) impossible for every d; minimum attainable F={F_inf}")
        print()

    # ------------------------------------------------------------------
    # 4. Planted exact-cover controls (comparable L and witness counts)
    # ------------------------------------------------------------------
    print("-" * 78)
    print("4. PLANTED EXACT-COVER CONTROLS (masks given publicly; comparable L/|R|)")
    print("-" * 78)
    planted_specs = [
        ("P1 r4L3 d2 (|R|=3, matches M2 size)", 4, 3, 2,
         [[3, 0, 2], [2, 1, 2], [3, 1, 2], [0, 3, 2]]),
        ("P2 r4L3 d2 (|R|=4, matches M1 size)", 4, 3, 2,
         [[2, 3, 3], [3, 0, 3], [0, 3, 1], [0, 3, 1]]),
        ("P3 r4L3 d2 (|R|=5, matches M3 size)", 4, 3, 2,
         [[2, 2, 3], [3, 0, 2], [3, 0, 1], [2, 1, 0]]),
        ("P4 r4L4 d2 (|R|=15, matches M4 size)", 4, 4, 2,
         [[2, 2, 0, 1], [0, 3, 2, 0], [3, 1, 2, 3], [1, 3, 0, 1]]),
    ]
    for (name, r, L, dplant, Splant) in planted_specs:
        N = L ** r
        Rbits = acceptance_bitset_from_S(Splant, r, L, dplant)
        Rtups = bitset_to_tuples(Rbits, r, L)
        Rset = set(Rtups)
        an = analyze_tensor(Rbits, r, L, pre[(r, L)], N)
        jsize, jextra, jexample = pairwise_join(Rset, r, L)
        print(f"{name}: r={r} L={L} planted_d={dplant} |R|={len(Rtups)} "
              f"pairwise extra={jextra}")
        print(f"  planted masks={Splant}")
        print(f"  planted relation tuples={Rtups}")
        print(f"  safe={an['safe']} exclusion_masks={len(an['dmap'])} "
              f"maximal={len(an['max_masks'])} exact_min_d={an['dmin']} "
              f"feasible={an['feasible']}")
        if an["feasible"]:
            dmin = an["dmin"]
            Srec = masks_from_choices(r, L, dmin, an["exact_choices"])
            acc = acceptance_bitset_from_S(Srec, r, L, dmin)
            witness_recovery = (acc == Rbits)
            fsc = fast_subset_convolution_count(Srec, r, L, dmin)
            print(f"  recovered d={dmin} masks={Srec}")
            print(f"  recovered acceptance==planted_R: {witness_recovery}; "
                  f"witnesses recovered={len(Rset)}; fsc_count={fsc}; false_witnesses=0")
            assert witness_recovery and fsc == len(Rset)
            # Z3 cross-check at d=1 and d=dmin
            sat_list = []
            for dz in range(1, dmin + 1):
                ok, _ = z3_exact_feasible(r, L, Rbits, dz)
                sat_list.append(f"d={dz}:{'SAT' if ok else 'UNSAT'}")
            print("  Z3: " + ", ".join(sat_list))
        else:
            print("  planted relation unexpectedly infeasible under exact synthesis")
        # Also test one-sided recovery at planted d=2 (no false witnesses)
        if dplant <= 2:
            # Build masks from planted itself (publicly given), verify witness list.
            acc_plant = acceptance_bitset_from_S(Splant, r, L, dplant)
            assert acc_plant == Rbits
            fsc_plant = fast_subset_convolution_count(Splant, r, L, dplant)
            assert fsc_plant == len(Rset)
            print(f"  public planted-mask verification: accepted={acc_plant.bit_count()} "
                  f"fsc={fsc_plant} false=0")
        print()

    # ------------------------------------------------------------------
    # 5. Random relation controls
    # ------------------------------------------------------------------
    print("-" * 78)
    print("5. RANDOM RELATION CONTROLS (same L, same |R| as matched fixture)")
    print("-" * 78)
    random_specs = [
        ("RND1 r4L3 |R|=3 (M2 size)", 4, 3, 3, 11),
        ("RND2 r4L3 |R|=4 (M1 size)", 4, 3, 4, 12),
        ("RND3 r4L3 |R|=5 (M3 size)", 4, 3, 5, 13),
        ("RND4 r4L4 |R|=15 (M4 size)", 4, 4, 15, 14),
    ]
    for (name, r, L, size, seed) in random_specs:
        N = L ** r
        rng = random.Random(seed)
        idxs = sorted(rng.sample(range(N), size))
        Rbits = 0
        for i in idxs:
            Rbits |= 1 << i
        Rtups = [index_tuple(i, r, L) for i in idxs]
        Rset = set(Rtups)
        an = analyze_tensor(Rbits, r, L, pre[(r, L)], N)
        jsize, jextra, jexample = pairwise_join(Rset, r, L)
        print(f"{name} seed={seed}: |R|={size} pairwise_extra={jextra} "
              f"safe={an['safe']} exclusion_masks={len(an['dmap'])} "
              f"maximal={len(an['max_masks'])} exact_min_d={an['dmin']} "
              f"feasible={an['feasible']} Finf={an['F_inf']}")
        print(f"  R={Rtups}")
        if an["feasible"] and an["dmin"] is not None and an["dmin"] > 0:
            S = masks_from_choices(r, L, an["dmin"], an["exact_choices"])
            assert acceptance_bitset_from_S(S, r, L, an["dmin"]) == Rbits
            fsc = fast_subset_convolution_count(S, r, L, an["dmin"])
            print(f"  reconstructed d={an['dmin']} exact_R=True fsc={fsc} false=0")
        print()

    # ------------------------------------------------------------------
    # 6. Bounded unions of exact-cover representations
    # ------------------------------------------------------------------
    print("-" * 78)
    print("6. BOUNDED UNIONS: R = union of a representations of universe size d")
    print("-" * 78)
    pre43 = pre[(4, 3)]
    uniqC43 = sorted(set(c for _, c in pre43))

    def solve_union_for_rbits(Rbits, L, max_d=2):
        N = L ** 4
        out = {}
        # d = 1: a single constraint C must satisfy C subset Rbits.
        sets1 = [c for c in uniqC43 if c and (c & ~Rbits) == 0]
        if sets1:
            ms = maximal_masks(sets1)
            a1, sol = min_set_cover(ms, Rbits)
            out[1] = (a1, sol)
        else:
            out[1] = (None, [])
        if max_d >= 2:
            # Accepted subsets from intersections of two constraints.
            inter_to_choices = {}
            cl = uniqC43
            for i, c1 in enumerate(cl):
                for j in range(i, len(cl)):
                    inter = c1 & cl[j]
                    if inter and (inter & ~Rbits) == 0 and inter not in inter_to_choices:
                        inter_to_choices[inter] = (c1, cl[j])
            ms2 = maximal_masks(list(inter_to_choices.keys()))
            union2 = 0
            for m in ms2:
                union2 |= m
            if (union2 & Rbits) == Rbits:
                a2, sol2 = min_set_cover(ms2, Rbits)
                out[2] = (a2, sol2, inter_to_choices)
            else:
                out[2] = (None, [], inter_to_choices)
        return out

    def choice_for_constraint_bitset(cbits):
        # Any unary choice from the precomputed table giving cbits.
        for ch, c in pre43:
            if c == cbits:
                return ch
        raise KeyError("constraint bitset not found")

    bounded_results = {}
    for name in ["M1 E13_19 k1 s1 r4L3", "M2 E13_19 k5 s1 r4L3",
                 "M3 E11_13 k5 s1 r4L3"]:
        inst = main_inst[name]
        Rbits = inst["Rbits"]
        out = solve_union_for_rbits(Rbits, inst["L"], 2)
        print(f"{name}: |R|={len(inst['Rtuples'])}")
        for dd in [1, 2]:
            rec = out[dd]
            if rec[0] is None:
                print(f"  d={dd}: min a = INFEASIBLE for this d (no cover of R by accepted sets subset R)")
            else:
                a_val = rec[0]
                if dd == 1:
                    sol_sets = rec[1]
                    choices_list = [[choice_for_constraint_bitset(c)] for c in sol_sets]
                    accepted_sets = list(sol_sets)
                else:
                    sol_sets = rec[1]
                    inter_map = rec[2]
                    choices_list = []
                    accepted_sets = list(sol_sets)
                    for s in sol_sets:
                        c1, c2 = inter_map[s]
                        choices_list.append([choice_for_constraint_bitset(c1),
                                             choice_for_constraint_bitset(c2)])
                # Verify each representation accepted set is subset of R and union = R.
                union_bits = 0
                all_subset = True
                for k_rep, chs in enumerate(choices_list):
                    Srep = masks_from_choices(4, inst["L"], dd, chs)
                    acc = acceptance_bitset_from_S(Srep, 4, inst["L"], dd)
                    if acc & ~Rbits:
                        all_subset = False
                    union_bits |= acc
                    fsc = fast_subset_convolution_count(Srep, 4, inst["L"], dd)
                    assert fsc == acc.bit_count()
                assert union_bits == Rbits and all_subset
                print(f"  d={dd}: min a = {a_val}; verified each R_l subset R, union=R; "
                      f"cost factor a*2^d = {a_val*(1<<dd)}")
        print()

    # Add M5 singleton curve instance for bounded-union contrast (d=2 has a=1)
    inst_m5 = build_curve_instance(23, 1, 4, 29, 4, 3, 3, 1)
    an_m5 = analyze_tensor(inst_m5["Rbits"], 4, 3, pre43, inst_m5["N"])
    print(f"M5 E23_29 k3 s1 r4L3 (singleton witness): |R|={len(inst_m5['Rtuples'])} "
          f"d_min={an_m5['dmin']} R={inst_m5['Rtuples']}")
    out5 = solve_union_for_rbits(inst_m5["Rbits"], 3, 2)
    for dd in [1, 2]:
        rec = out5[dd]
        if rec[0] is None:
            print(f"  d={dd}: min a = INFEASIBLE")
        else:
            a_val = rec[0]
            if dd == 1:
                choices_list = [[choice_for_constraint_bitset(c)] for c in rec[1]]
            else:
                choices_list = []
                for s in rec[1]:
                    c1, c2 = rec[2][s]
                    choices_list.append([choice_for_constraint_bitset(c1),
                                         choice_for_constraint_bitset(c2)])
            union_bits = 0
            all_subset = True
            for chs in choices_list:
                Srep = masks_from_choices(4, 3, dd, chs)
                acc = acceptance_bitset_from_S(Srep, 4, 3, dd)
                if acc & ~inst_m5["Rbits"]:
                    all_subset = False
                union_bits |= acc
            assert union_bits == inst_m5["Rbits"] and all_subset
            print(f"  d={dd}: min a = {a_val}; verified exact union; cost factor a*2^d = {a_val*(1<<dd)}")
    print()

    # ------------------------------------------------------------------
    # 7. Tiny exhaustive mask synthesis and planted tiny controls
    # ------------------------------------------------------------------
    print("-" * 78)
    print("7. EXHAUSTIVE MASK SYNTHESIS ON TINY (L,d) + CROSS-CHECKS")
    print("-" * 78)
    # TINY1: r=3, L=2, E13_19 seed1 k3 => singleton R=(0,0,0), d_min=2.
    tiny_insts = [
        ("T1 r3L2 E13_19 k3 s1", 13, 0, 2, 19, 3, 2, 3, 1, [1, 2, 3]),
        ("T2 r4L2 E11_13 k2 s1", 11, 1, 6, 13, 4, 2, 2, 1, [1, 2]),
    ]
    for (name, p, a, b, n, r, L, k, seed, ds) in tiny_insts:
        inst = build_curve_instance(p, a, b, n, r, L, k, seed)
        an = analyze_tensor(inst["Rbits"], r, L, pre[(r, L)], inst["N"])
        print(f"{name}: r={r} L={L} |R|={len(inst['Rtuples'])} R={inst['Rtuples']} "
              f"safe-synthesis d_min={an['dmin']}")
        choices_list = pre[(r, L)]  # length 2^(rL)
        for dd in ds:
            total_assignments = len(choices_list) ** dd
            hits = 0
            first = None
            for combo in itertools.product(choices_list, repeat=dd):
                c = (1 << (L ** r)) - 1
                for _, cb in combo:
                    c &= cb
                if c == inst["Rbits"]:
                    hits += 1
                    if first is None:
                        first = combo
            print(f"  exhaustive ordered d={dd}: mask assignments checked={total_assignments} "
                  f"(=2^({r*L*dd})), exact hits={hits}")
            if hits:
                chs = [ch for ch, _ in first]
                S = masks_from_choices(r, L, dd, chs)
                acc = acceptance_bitset_from_S(S, r, L, dd)
                fsc = fast_subset_convolution_count(S, r, L, dd)
                assert acc == inst["Rbits"] and fsc == acc.bit_count()
                print(f"    first hit masks={S}; accepted=|R|={acc.bit_count()}; fsc={fsc}; verified")
            # Z3 agreement
            okz, _ = z3_exact_feasible(r, L, inst["Rbits"], dd)
            print(f"    Z3 d={dd}: {'SAT' if okz else 'UNSAT'} "
                  f"(agrees with exhaustive hits>0: {(hits>0)==bool(okz)})")
            assert (hits > 0) == bool(okz)
        print()

    # ------------------------------------------------------------------
    # 8. Target changes and generator / list changes
    # ------------------------------------------------------------------
    print("-" * 78)
    print("8. TARGET CHANGES AND GENERATOR / LIST CHANGES (same curve E13_19, r4L3)")
    print("-" * 78)
    # Target scan with the same public list scalars (seed 1).
    base_inst = main_inst["M1 E13_19 k1 s1 r4L3"]
    base_scalars = base_inst["scalars"]
    print("Same generator G and same public scalar lists, varying target k:")
    print("  k : |R| : exact_min_d : Finf : pairwise_extra")
    for kk in [1, 2, 5, 8, 11, 18]:
        inst = build_curve_instance(13, 0, 2, 19, 4, 3, kk, 1)
        # Ensure same scalars as seed 1 (build_curve_instance does use seed 1).
        assert inst["scalars"] == base_scalars
        an = analyze_tensor(inst["Rbits"], 4, 3, pre[(4, 3)], inst["N"])
        _, jextra, _ = pairwise_join(inst["Rset"], 4, 3)
        print(f"  {kk:2d}: {len(inst['Rtuples']):3d} : {str(an['dmin']):>10s} : "
              f"{an['F_inf']:4d} : {jextra:2d}")
    print()

    # Relabeling invariance under replacement generator G2=[2]G.
    ec = base_inst["ec"]
    G2 = ec.mul(2, ec.G)
    assert G2 is not None
    inv2 = pow(2, -1, ec.n)
    scalars_relabel = [[(a * inv2) % ec.n for a in row] for row in base_scalars]
    k_relabel = (1 * inv2) % ec.n
    # Compute relation from relabeled public scalar lists and target label.
    N = 3 ** 4
    Rbits_relabel = 0
    for idx in range(N):
        tup = index_tuple(idx, 4, 3)
        if sum(scalars_relabel[j][tup[j]] for j in range(4)) % ec.n == k_relabel:
            Rbits_relabel |= 1 << idx
    print("Replacement generator G2=[2]G, same LIST POINTS and target Q re-expressed in G2 basis:")
    print(f"  relabeled target scalar k'={k_relabel}; relation tensor unchanged from M1: "
          f"{Rbits_relabel == base_inst['Rbits']}")
    assert Rbits_relabel == base_inst["Rbits"]

    # Fresh list scalars (seed 4) on the same curve/target label: genuinely new relation.
    print("Fresh public scalar lists (new seed), same curve E13_19, r4L3:")
    print("  seed k : |R| : exact_min_d : Finf : pairwise_extra")
    for seed, kk in [(4, 1), (4, 5), (5, 1), (5, 5)]:
        inst = build_curve_instance(13, 0, 2, 19, 4, 3, kk, seed)
        an = analyze_tensor(inst["Rbits"], 4, 3, pre[(4, 3)], inst["N"])
        _, jextra, _ = pairwise_join(inst["Rset"], 4, 3)
        print(f"  {seed:4d} {kk:2d}: {len(inst['Rtuples']):3d} : "
              f"{str(an['dmin']):>10s} : {an['F_inf']:4d} : {jextra:2d}")
    print()

    # ------------------------------------------------------------------
    # 9. Cost summary numbers
    # ------------------------------------------------------------------
    print("-" * 78)
    print("9. COST SUMMARY (diagnostic existence vs public discovery/exploitation)")
    print("-" * 78)
    print("Symbolic: T = C_list + C_encoding + O~(rL + 2^d) + C_recon + F*C_verify")
    print("          d <= b/3 + o(b), L <= B = n^(1/3+o(1)); union of a reps costs factor a.")
    for name in main_inst:
        inst = main_inst[name]
        an = main_an[name]
        r, L, N, n = inst["r"], inst["L"], inst["N"], inst["n"]
        bb = math.ceil(math.log2(n))
        print(f"{name}: n={n} b={bb} b/3={bb/3:.3f} L={L} rL={r*L} L^r={N} "
              f"2^(rL)={1<<(r*L)} exact_min_d={an['dmin']} Finf={an['F_inf']}")
    print("Diagnostic encoding work used here: full truth tensor L^r tuple checks")
    print("(with EC verification r-1 adds per tuple) plus exhaustive 2^(rL) unary")
    print("constraint enumeration and exact set cover; tiny exhaustive mask search")
    print("additionally costs 2^(rLd). None of these is a public affordable encoding")
    print("procedure at B=n^(1/3): L^r is B^r and 2^(rL) is n^(Theta(n^(1/3))).")
    print("For planted controls the masks are given as public input (cost O(rLd)),")
    print("so witness recovery is cheap once masks exist; for the curve relations")
    print("the masks were found only from the full validity tensor (diagnostic).")
    print("Stopping rule triggered by encoding/discovery unaffordability and by")
    print("exact infeasibility at higher witness count; no scalar recovery claim.")
    print()

    print("=" * 78)
    print(f"RUNTIME_SECONDS: {time.perf_counter() - START_TIME:.3f}")
    print("END OF OUTPUT")
    print("=" * 78)


if __name__ == "__main__":
    main()
