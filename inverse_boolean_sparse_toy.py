#!/usr/bin/env python3
"""
Priority 4 diagnostic: sparse inverse Boolean representations for scalar parity
on ordinary prime-field ECDLP toy fixtures.

Known-label diagnostic only.  For P=[k]G we test exact F2 representability (and
held-out generalization) of k mod 2 from degree-<=2 Boolean monomials of:
  * canonical x,y coordinate bits (reproduction of Codex baseline),
  * Euclidean-word encoding bits of (p,x_hat), (p,y_hat),
  * selected integer carry bits of x+y and x*y,
and from a fixed greedy family of small single-literal decision lists.

No claim of an O(n^(1/3)) algorithm is made.  All arithmetic is exact.
"""

import math
import random
import time

FIXTURES = [
    ("T1009", 1009, 1, 14, 1013, (0, 425)),
    ("T2003", 2003, 896, 1219, 2039, (1, 46)),
    ("T3001", 3001, 1159, 1467, 3019, (1, 714)),
    ("T4001", 4001, 2763, 1486, 3917, (3, 1329)),
    ("T16", 65353, 1, 16, 65003, (1, 15165)),
]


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
        lam = ((3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def make_points(fixture, limit):
    name, p, a, b, n, G = fixture
    cur = None
    pts = []
    for k in range(1, limit + 1):
        cur = point_add(cur, G, p, a)
        assert cur is not None, (name, k)
        pts.append((k, cur[0], cur[1]))
    return pts


def euclid_bits(p, z):
    """4 Boolean bits of the Euclidean word of (p,z).
    z=0 convention: empty word, ell=0, all sums 0.
    Bits: ell mod 2, floor(ell/2) mod 2, sum(a_i) mod 2,
          high bit of alternating sum S=sum (-1)^(i-1) a_i modulo 4.
    """
    if z == 0:
        return (0, 0, 0, 0)
    aa = p
    bb = z
    qs = []
    while bb:
        q, r = divmod(aa, bb)
        qs.append(q)
        aa, bb = bb, r
    ell = len(qs)
    s = sum(qs)
    alt = 0
    sign = 1
    for q in qs:
        alt += sign * q
        sign = -sign
    return (ell & 1, (ell >> 1) & 1, s & 1, (alt % 4) >> 1)


def carry_bits(x, y, B):
    """8 selected integer carry bits (positions B-1,B-2,B//2,B//2-1):
    first 4: carries into those positions in ordinary binary addition x+y;
    next 4: low bits of schoolbook multiplication carries into those columns.
    """
    positions = (B - 1, B - 2, B // 2, B // 2 - 1)
    m = (1 << B) - 1
    add_c = []
    for i in positions:
        mask = (1 << i) - 1
        c = (((x & mask) + (y & mask)) >> i) & 1
        add_c.append(c)
    maxpos = positions[0]
    carry = 0
    mul_at = {}
    for i in range(maxpos):
        if i in positions:
            mul_at[i] = carry & 1
        s = carry
        a_lo = max(0, i - (B - 1))
        a_hi = min(B - 1, i)
        for a in range(a_lo, a_hi + 1):
            s += ((x >> a) & 1) * ((y >> (i - a)) & 1)
        carry = s >> 1
    mul_at[maxpos] = carry & 1
    mul_c = [mul_at[i] for i in positions]
    return tuple(add_c + mul_c)


def build_base_bits(pts, p, B):
    out = []
    for k, x, y in pts:
        cb = tuple((x >> i) & 1 for i in range(B)) + tuple(
            (y >> i) & 1 for i in range(B)
        )
        eb = euclid_bits(p, x) + euclid_bits(p, y)
        kb = carry_bits(x, y, B)
        out.append(cb + eb + kb)
    return out


class DictSpec:
    def __init__(self, name, m, var_indices):
        self.name = name
        self.m = m
        self.var_indices = tuple(var_indices)
        self.R = 1 + m + m * (m - 1) // 2
        self.single = [1 << (1 + i) for i in range(m)]
        self.pairbit = [[0] * m for _ in range(m)]
        idx = 1 + m
        for i in range(m):
            for j in range(i + 1, m):
                self.pairbit[i][j] = 1 << idx
                idx += 1
        assert idx == self.R

    def rows(self, base_bits):
        out = []
        vi = self.var_indices
        single = self.single
        pairbit = self.pairbit
        for bs in base_bits:
            active = [i for i, src in enumerate(vi) if bs[src]]
            row = 1
            for i in active:
                row |= single[i]
            la = len(active)
            for ai in range(la):
                i = active[ai]
                pi = pairbit[i]
                for aj in range(ai + 1, la):
                    row |= pi[active[aj]]
            out.append(row)
        return out


def make_specs(B):
    coord = list(range(2 * B))
    eb = list(range(2 * B, 2 * B + 8))
    kb = list(range(2 * B + 8, 2 * B + 16))
    specs = [
        DictSpec("Q2_coord", 2 * B, coord),
        DictSpec("E2_only", 8, eb),
        DictSpec("Q2_plus_E", 2 * B + 8, coord + eb),
        DictSpec("C2_only", 8, kb),
        DictSpec("Q2_plus_C", 2 * B + 8, coord + kb),
    ]
    return specs


def gf2_rank(rows, R):
    basis = [0] * R
    rank = 0
    for mask in rows:
        m = mask
        while m:
            p = m.bit_length() - 1
            bm = basis[p]
            if bm:
                m ^= bm
            else:
                basis[p] = m
                rank += 1
                break
    return rank


def first_bad_sample(rows, labels, R):
    bm = [0] * R
    bb = [0] * R
    rank = 0
    for idx, (mask, lab) in enumerate(zip(rows, labels), start=1):
        m = mask
        b = lab
        while m:
            p = m.bit_length() - 1
            if bm[p]:
                m ^= bm[p]
                b ^= bb[p]
            else:
                bm[p] = m
                bb[p] = b
                rank += 1
                break
        else:
            if b:
                return idx, rank
    return None, rank


def collect_independent(rows, labels, limit, R):
    basis = [0] * R
    indep = []
    for idx in range(min(limit, len(rows))):
        mask = rows[idx]
        m = mask
        while m:
            p = m.bit_length() - 1
            bm = basis[p]
            if bm:
                m ^= bm
            else:
                basis[p] = m
                indep.append((mask, labels[idx]))
                break
    return indep


def solve_linear(equations, R):
    bm = [0] * R
    bb = [0] * R
    for mask, b in equations:
        m = mask
        while m:
            p = m.bit_length() - 1
            if bm[p]:
                m ^= bm[p]
                b ^= bb[p]
            else:
                bm[p] = m
                bb[p] = b
                break
        else:
            if b:
                return None
    w = 0
    for p in range(R):
        if bm[p]:
            lower = bm[p] & ((1 << p) - 1)
            val = bb[p] ^ ((w & lower).bit_count() & 1)
            if val:
                w |= 1 << p
    return w


def accuracy(rows, labels, w):
    if not rows:
        return float("nan")
    hits = 0
    for row, lab in zip(rows, labels):
        if ((w & row).bit_count() & 1) == lab:
            hits += 1
    return hits / len(rows)


def random_balanced_prefix(rng, n, L):
    """Prefix of a uniformly random permutation of scalar-parity labels
    on k=1..n-1 (n odd, (n-1)/2 ones and (n-1)/2 zeros)."""
    rem1 = (n - 1) // 2
    rem = n - 1
    out = []
    for _ in range(L):
        if rng.randrange(rem) < rem1:
            out.append(1)
            rem1 -= 1
        else:
            out.append(0)
        rem -= 1
    return out


def cycle_labels(n, L, u):
    return [((u * k) % n) & 1 for k in range(1, L + 1)]


def med(xs):
    ys = sorted(xs)
    m = len(ys)
    if m % 2:
        return ys[m // 2]
    return 0.5 * (ys[m // 2 - 1] + ys[m // 2])


def heldout_eval(rows, labels, M_fit, M_test, R):
    indep = collect_independent(rows, labels, M_fit, R)
    w = solve_linear(indep, R)
    test_rows = rows[M_fit:M_fit + M_test]
    test_labels = labels[M_fit:M_fit + M_test]
    acc = accuracy(test_rows, test_labels, w) if w is not None else 0.0
    return len(indep), acc


def greedy_decision_list(bits_rows, labels, nvars, max_rules=8):
    """Pre-registered greedy sparse single-literal decision list.
    Rules are (variable index, required value, output).  Prefers pure rules
    (all covered remaining examples share one label), maximizing covered count;
    falls back to maximum net gain if no pure rule exists.  Default is majority
    label of remaining examples (tie -> 0).
    """
    rem = [(v, lab) for v, lab in zip(bits_rows, labels)]
    rules = []
    for _ in range(max_rules):
        if not rem:
            break
        best = None
        # pure rules first
        for i in range(nvars):
            cnt0 = cnt1 = one0 = one1 = 0
            bit = 1 << i
            for v, lab in rem:
                if v & bit:
                    cnt1 += 1
                    if lab:
                        one1 += 1
                else:
                    cnt0 += 1
                    if lab:
                        one0 += 1
            for val, cnt, ones in ((0, cnt0, one0), (1, cnt1, one1)):
                if cnt == 0:
                    continue
                if ones == 0 or ones == cnt:
                    out = 1 if ones == cnt else 0
                    key = (1, cnt, -i, -val)
                    if best is None or key > best[0]:
                        best = (key, i, val, out, True)
                else:
                    gain = abs(2 * ones - cnt)
                    if gain > 0:
                        out = 1 if ones > cnt - ones else 0
                        key = (0, gain, -i, -val)
                        if best is None or key > best[0]:
                            best = (key, i, val, out, False)
        if best is None or best[0][1] <= 0:
            break
        _, i, val, out, _pure = best
        rules.append((i, val, out))
        bit = 1 << i
        if val:
            rem = [(v, lab) for v, lab in rem if not (v & bit)]
        else:
            rem = [(v, lab) for v, lab in rem if (v & bit)]
    if rem:
        ones = sum(lab for _, lab in rem)
        default = 1 if ones * 2 > len(rem) else 0
    else:
        default = 0
    return rules, default


def dl_predict(v, rules, default):
    for i, val, out in rules:
        if ((v >> i) & 1) == val:
            return out
    return default


def dl_accuracy(bits_rows, labels, rules, default):
    if not bits_rows:
        return float("nan")
    hits = 0
    for v, lab in zip(bits_rows, labels):
        if dl_predict(v, rules, default) == lab:
            hits += 1
    return hits / len(bits_rows)


def bits_to_int(bits_rows, var_indices=None):
    out = []
    for bs in bits_rows:
        if var_indices is None:
            idxs = range(len(bs))
        else:
            idxs = var_indices
        v = 0
        for j, src in enumerate(idxs):
            if bs[src]:
                v |= 1 << j
        out.append(v)
    return out


def main():
    t_start = time.perf_counter()
    rng = random.Random(20261215)
    BASELINE_TRIALS = 40
    EXP_TRIALS = 16
    DL_TRIALS = 10

    print("Priority 4: sparse inverse Boolean representations (scalar parity k mod 2)")
    print("Known-label diagnostic on five prime-order prime-field toy fixtures.")
    print("Features are square-free Boolean monomials over F2; elimination is exact.")
    print()

    # ---------------------------------------------------------------
    # Baseline + feature-family runs
    # ---------------------------------------------------------------
    baseline_summary = []
    expansion_summary = []

    for fixture in FIXTURES:
        name, p, a, b, n, G = fixture
        B = p.bit_length()
        avail = (n - 1) if n <= 5000 else 3000
        pts = make_points(fixture, avail)
        kvals = [k for k, _, _ in pts]
        true_labels = [k & 1 for k in kvals]
        base_bits = build_base_bits(pts, p, B)
        specs = make_specs(B)
        spec_by_name = {s.name: s for s in specs}

        # ---------------- Baseline Q2_coord ----------------
        spec = spec_by_name["Q2_coord"]
        rows = spec.rows(base_bits)
        R = spec.R
        fb, rk_bad = first_bad_sample(rows, true_labels, R)
        full_rank = gf2_rank(rows, R)
        full_exact_rank = (avail == n - 1) or (full_rank == R)

        # sequential-control distributions
        rnd_bad = []
        cyc_bad = []
        for _ in range(BASELINE_TRIALS):
            labs = random_balanced_prefix(rng, n, len(rows))
            fb_c, _ = first_bad_sample(rows, labs, R)
            rnd_bad.append(fb_c if fb_c is not None else len(rows) + 1)
        for _ in range(BASELINE_TRIALS):
            u = rng.randrange(1, n)
            labs = cycle_labels(n, len(rows), u)
            fb_c, _ = first_bad_sample(rows, labs, R)
            cyc_bad.append(fb_c if fb_c is not None else len(rows) + 1)

        # held-out fit on first R+100 rows, test next <=1000 points
        M_fit = min(len(rows), R + 100)
        M_test = min(1000, len(rows) - M_fit)
        trained_rank, ho_true = heldout_eval(rows, true_labels, M_fit, M_test, R)
        ho_rnd = []
        ho_cyc = []
        for _ in range(15):
            labs = random_balanced_prefix(rng, n, M_fit + M_test)
            _, acc = heldout_eval(rows, labs, M_fit, M_test, R)
            ho_rnd.append(acc)
        for _ in range(15):
            u = rng.randrange(1, n)
            labs = cycle_labels(n, M_fit + M_test, u)
            _, acc = heldout_eval(rows, labs, M_fit, M_test, R)
            ho_cyc.append(acc)

        baseline_summary.append({
            "name": name, "p": p, "n": n, "B": B, "R": R,
            "first_bad": fb, "rank_bad": rk_bad,
            "full_rank": full_rank, "full_rank_exact": full_exact_rank,
            "avail": avail, "n_minus_1": n - 1,
            "rnd_med": med(rnd_bad), "rnd_min": min(rnd_bad), "rnd_max": max(rnd_bad),
            "cyc_med": med(cyc_bad), "cyc_min": min(cyc_bad), "cyc_max": max(cyc_bad),
            "rnd_frac_le": sum(1 for x in rnd_bad if x <= (fb or 10**9)) / len(rnd_bad),
            "cyc_frac_le": sum(1 for x in cyc_bad if x <= (fb or 10**9)) / len(cyc_bad),
            "M_fit": M_fit, "M_test": M_test, "trained_rank": trained_rank,
            "ho_true": ho_true, "ho_rnd_mean": sum(ho_rnd) / len(ho_rnd),
            "ho_rnd_min": min(ho_rnd), "ho_rnd_max": max(ho_rnd),
            "ho_cyc_mean": sum(ho_cyc) / len(ho_cyc),
            "ho_cyc_min": min(ho_cyc), "ho_cyc_max": max(ho_cyc),
        })

        # ---------------- Narrow expansions ----------------
        for sname in ("E2_only", "Q2_plus_E", "C2_only", "Q2_plus_C"):
            sp = spec_by_name[sname]
            rws = sp.rows(base_bits)
            Rr = sp.R
            fb_e, rk_e = first_bad_sample(rws, true_labels, Rr)
            rank_e = gf2_rank(rws, Rr)
            exact_full_rank_e = (avail == n - 1) or (rank_e == Rr)
            # exact consistency over all available points (for small fixtures
            # available is the complete nonzero orbit)
            exact_consistent = (fb_e is None) and (avail == n - 1)
            # random-label sequential controls (fewer trials; same diagnostic)
            rnd_e = []
            for _ in range(EXP_TRIALS):
                labs = random_balanced_prefix(rng, n, len(rws))
                fbc, _ = first_bad_sample(rws, labs, Rr)
                rnd_e.append(fbc if fbc is not None else len(rws) + 1)
            cyc_e = []
            for _ in range(EXP_TRIALS):
                u = rng.randrange(1, n)
                labs = cycle_labels(n, len(rws), u)
                fbc, _ = first_bad_sample(rws, labs, Rr)
                cyc_e.append(fbc if fbc is not None else len(rws) + 1)
            Mf = min(len(rws), Rr + 100)
            Mt = min(1000, len(rws) - Mf)
            tr_e, ho_t = heldout_eval(rws, true_labels, Mf, Mt, Rr)
            ho_re = []
            ho_ce = []
            for _ in range(EXP_TRIALS):
                labs = random_balanced_prefix(rng, n, Mf + Mt)
                _, acc = heldout_eval(rws, labs, Mf, Mt, Rr)
                ho_re.append(acc)
            for _ in range(EXP_TRIALS):
                u = rng.randrange(1, n)
                labs = cycle_labels(n, Mf + Mt, u)
                _, acc = heldout_eval(rws, labs, Mf, Mt, Rr)
                ho_ce.append(acc)
            expansion_summary.append({
                "name": name, "mode": sname, "m": sp.m, "R": Rr,
                "first_bad": fb_e, "rank_bad": rk_e, "rank_avail": rank_e,
                "full_rank_exact": exact_full_rank_e,
                "avail": avail, "n_minus_1": n - 1,
                "exact_consistent": exact_consistent,
                "rnd_med": med(rnd_e), "rnd_min": min(rnd_e), "rnd_max": max(rnd_e),
                "cyc_med": med(cyc_e), "cyc_min": min(cyc_e), "cyc_max": max(cyc_e),
                "M_fit": Mf, "M_test": Mt, "trained_rank": tr_e,
                "ho_true": ho_t, "ho_rnd_mean": sum(ho_re) / len(ho_re),
                "ho_rnd_min": min(ho_re), "ho_rnd_max": max(ho_re),
                "ho_cyc_mean": sum(ho_ce) / len(ho_ce),
                "ho_cyc_min": min(ho_ce), "ho_cyc_max": max(ho_ce),
            })

        # ---------------- Sparse decision lists ----------------
        nvars_coord = 2 * B
        nvars_aug = 2 * B + 16
        M_train_dl = min(len(pts), max(200, min(2000, (n - 1) // 2)))
        M_train_dl = min(M_train_dl, len(pts) - 1)
        M_test_dl = min(1000, len(pts) - M_train_dl)
        if M_test_dl <= 0:
            M_train_dl = max(1, len(pts) // 2)
            M_test_dl = len(pts) - M_train_dl
        for dlname, nvars in (("DL8_coord", nvars_coord), ("DL8_aug", nvars_aug)):
            bints = bits_to_int(base_bits, list(range(nvars)))
            tr_bits = bints[:M_train_dl]
            tr_labs = true_labels[:M_train_dl]
            te_bits = bints[M_train_dl:M_train_dl + M_test_dl]
            te_labs = true_labels[M_train_dl:M_train_dl + M_test_dl]
            rules, default = greedy_decision_list(tr_bits, tr_labs, nvars, 8)
            tr_acc = dl_accuracy(tr_bits, tr_labs, rules, default)
            te_acc = dl_accuracy(te_bits, te_labs, rules, default)
            fit_trials = []
            for _ in range(DL_TRIALS):
                labs = random_balanced_prefix(rng, n, M_train_dl + M_test_dl)
                r2, d2 = greedy_decision_list(tr_bits, labs[:M_train_dl], nvars, 8)
                fit_trials.append(dl_accuracy(te_bits, labs[M_train_dl:], r2, d2))
            # positive control: linear separator check + OR decision list
            # on two coordinate bits x0 OR y0 (both present in coord and aug)
            pos_bits = [((v & 1) | ((v >> B) & 1)) for v in bints]
            pos_labs = pos_bits
            prules, pdefault = greedy_decision_list(tr_bits, pos_labs[:M_train_dl], nvars, 8)
            p_tr = dl_accuracy(tr_bits, pos_labs[:M_train_dl], prules, pdefault)
            p_te = dl_accuracy(te_bits, pos_labs[M_train_dl:M_train_dl + M_test_dl], prules, pdefault)
            print(
                f"DL {name:5s} {dlname:9s} nvars={nvars:2d} rules={len(rules)} "
                f"train_acc={tr_acc:.3f} heldout_acc={te_acc:.3f} "
                f"rand_ctrl_mean={sum(fit_trials)/len(fit_trials):.3f} "
                f"[{min(fit_trials):.3f},{max(fit_trials):.3f}] "
                f"pos_ctrl=(tr {p_tr:.3f}, ho {p_te:.3f}, rules {len(prules)})"
            )

        # linear positive control on this fixture for Q2_coord and Q2_plus_E/C:
        # choose sparse coefficient mask in each feature span; verify 100% ho
        for sname in ("Q2_coord", "Q2_plus_E", "Q2_plus_C"):
            sp = spec_by_name[sname]
            rws = sp.rows(base_bits)
            Rr = sp.R
            pos_mask = 1 | (1 << 1) | (1 << min(sp.m, Rr - 1))
            # add one pair feature bit if available
            if Rr > 1 + sp.m:
                pos_mask |= 1 << (1 + sp.m)
            pos_labels = [((row & pos_mask).bit_count() & 1) for row in rws]
            Mf = min(len(rws), Rr + 100)
            Mt = min(500, len(rws) - Mf)
            _, ho_p = heldout_eval(rws, pos_labels, Mf, Mt, Rr)
            fb_p, _ = first_bad_sample(rws, pos_labels, Rr)
            print(
                f"LINEAR POS CTRL {name:5s} {sname:9s} first_bad={fb_p} "
                f"heldout_acc={ho_p:.3f}"
            )
        print()
        print(f"Elapsed after {name}: {time.perf_counter() - t_start:.2f}s")

    # ---------------------------------------------------------------
    # Printed tables
    # ---------------------------------------------------------------
    print()
    print("=" * 100)
    print("BASELINE: Q2 coordinate-bit dictionary (2B bits, R=1+m+C(m,2))")
    print("=" * 100)
    print(
        "Fixture  p      n      B  R   full_rank  true_bad  rank_bad | "
        "random-label bad med[min,max]  frac<=true | cycle-preserving med[min,max] frac<=true"
    )
    for r in baseline_summary:
        print(
            f"{r['name']:7s} {r['p']:5d} {r['n']:6d} {r['B']:2d} {r['R']:3d} "
            f"{r['full_rank']:4d}{'*' if not r['full_rank_exact'] else ' '} "
            f"{str(r['first_bad']):>8s} {r['rank_bad']:8d} | "
            f"{r['rnd_med']:5.1f}[{r['rnd_min']},{r['rnd_max']}] {r['rnd_frac_le']:.2f} | "
            f"{r['cyc_med']:5.1f}[{r['cyc_min']},{r['cyc_max']}] {r['cyc_frac_le']:.2f}"
        )
    print("* T16 rank calculated on first 3000 points; full_rank=R proves full rank.")
    print()
    print("Baseline held-out fit: train rank independent rows from first R+100 points,")
    print("evaluate on next <=1000 disjoint points.  Accuracy random=0.5.")
    print(
        "Fixture  M_fit M_test train_rank true_ho_acc  rand_ctrl mean[min,max]   "
        "cycle_ctrl mean[min,max]"
    )
    for r in baseline_summary:
        print(
            f"{r['name']:7s} {r['M_fit']:5d} {r['M_test']:6d} {r['trained_rank']:10d} "
            f"{r['ho_true']:10.3f}  {r['ho_rnd_mean']:.3f}[{r['ho_rnd_min']:.3f},{r['ho_rnd_max']:.3f}] "
            f"  {r['ho_cyc_mean']:.3f}[{r['ho_cyc_min']:.3f},{r['ho_cyc_max']:.3f}]"
        )

    print()
    print("=" * 100)
    print("EXPANSIONS: Euclidean-word bits E (8) and selected carry bits C (8)")
    print("=" * 100)
    print(
        "Fixture Mode      m   R   full-rank  true_bad rank_bad  exact_all | "
        "rand bad med[min,max] | cycle bad med[min,max] | "
        "ho_true ho_rand mean[min,max] ho_cycle mean[min,max]"
    )
    for r in expansion_summary:
        fr = r["rank_avail"]
        frs = f"{fr:4d}" + (" " if r["full_rank_exact"] else "*")
        print(
            f"{r['name']:7s} {r['mode']:9s} {r['m']:2d} {r['R']:3d} {frs:>9s} "
            f"{str(r['first_bad']):>8s} {r['rank_bad']:8d} {str(r['exact_consistent']):>9s} | "
            f"{r['rnd_med']:5.1f}[{r['rnd_min']},{r['rnd_max']}] | "
            f"{r['cyc_med']:5.1f}[{r['cyc_min']},{r['cyc_max']}] | "
            f"{r['ho_true']:.3f} "
            f"{r['ho_rnd_mean']:.3f}[{r['ho_rnd_min']:.3f},{r['ho_rnd_max']:.3f}] "
            f"{r['ho_cyc_mean']:.3f}[{r['ho_cyc_min']:.3f},{r['ho_cyc_max']:.3f}]"
        )
    print("* rank_avail on first available points; for small fixtures available=n-1.")
    print()
    print(f"TOTAL RUNTIME: {time.perf_counter() - t_start:.2f}s")


if __name__ == "__main__":
    main()
