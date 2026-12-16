#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
C11-17: p-adic valuations of shifted bases at interpolation nodes.
Deterministic exact toy checker (Python standard library only).

Deliverable pair: C11_NONUNIT_PARTIAL_OPTION.md, this script, output txt.
No existing project file is modified. Toy algebra only; no full paper pipeline,
no asymptotic / practical ECDLP claim.

Ring convention (Zhang lifting.tex):
    R = (Z / M0 Z)[X]/(f~),  M0 = p^(e+1) = p^a,  f~ monic lift of irreducible f mod p.
    D_w = p^e D', p not dividing D', e = a-1.
    R is GR(p^a, m) (m = deg f); maximal ideal pR; residue field F_{p^m}.
    For x != 0, v_p(x) = max{v: x in p^v R} in {0,...,e}; v_p(0) = a = e+1.
    Unit iff v_p(x)=0; nonzero nonunit iff 1 <= v_p(x) <= e.
    For k >= 1: x^k = 0 in R  <=>  k * v_p(x) >= a  (non-strict threshold).
"""

import sys
import time
from itertools import product

T0 = time.perf_counter()

PASS = 0
FAIL = 0


def check(cond, msg="check"):
    global PASS, FAIL
    if cond:
        PASS += 1
    else:
        FAIL += 1
        print("  ASSERTION FAILED:", msg)


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# ---------------------------------------------------------------------------
# Ring R = (Z / p^a Z)[X]/(X^m + f_lo[m-1] X^(m-1) + ... + f_lo[0])
# f_lo entries in [0,p); a = e+1 is the modulus exponent.
# ---------------------------------------------------------------------------

class Ring:
    def __init__(self, p, a, m, f_lo):
        self.p = p
        self.a = a
        self.e = a - 1
        self.M = p ** a
        self.m = m
        self.f_lo = [c % self.M for c in f_lo]
        self.zero = tuple([0] * m)
        self.one = tuple([1] + [0] * (m - 1))
        self._inv_cache = {}

    def from_int(self, x):
        x %= self.M
        return (x,) + tuple([0] * (self.m - 1))

    def from_coords(self, c):
        return tuple(int(x) % self.M for x in c)

    def is_zero(self, x):
        return all(v == 0 for v in x)

    def eq(self, x, y):
        return x == y

    def add(self, x, y):
        M = self.M
        return tuple((u + v) % M for u, v in zip(x, y))

    def sub(self, x, y):
        M = self.M
        return tuple((u - v) % M for u, v in zip(x, y))

    def neg(self, x):
        M = self.M
        return tuple((-u) % M for u in x)

    def smul(self, c, x):
        M = self.M
        c %= M
        return tuple((c * u) % M for u in x)

    def mul(self, x, y):
        M = self.M
        m = self.m
        if m == 1:
            return ((x[0] * y[0]) % M,)
        tmp = [0] * (2 * m - 1)
        for i, xi in enumerate(x):
            if xi:
                for j, yj in enumerate(y):
                    if yj:
                        tmp[i + j] += xi * yj
        flo = self.f_lo
        for k in range(2 * m - 2, m - 1, -1):
            c = tmp[k] % M
            if c:
                base = k - m
                for i in range(m):
                    tmp[base + i] -= c * flo[i]
        return tuple(tmp[i] % M for i in range(m))

    def is_unit(self, x):
        p = self.p
        return any(c % p != 0 for c in x)

    def _poly_inv_mod_p(self, x):
        p = self.p
        m = self.m
        xp = tuple(c % p for c in x)
        key = xp
        if key in self._inv_cache:
            return self._inv_cache[key]
        if m == 1:
            res = (pow(xp[0], p - 2, p),)
            self._inv_cache[key] = res
            return res

        def trim(v):
            v = [c % p for c in v]
            while len(v) > 1 and v[-1] == 0:
                v.pop()
            return v

        def divmod_poly(u, v):
            u = trim(u[:])
            v = trim(v[:])
            invlead = pow(v[-1], p - 2, p)
            q = [0] * max(1, len(u) - len(v) + 1)
            while len(u) >= len(v) and not (len(u) == 1 and u[0] == 0):
                d = len(u) - len(v)
                c = (u[-1] * invlead) % p
                q[d] = c
                for i in range(len(v)):
                    u[d + i] = (u[d + i] - c * v[i]) % p
                u = trim(u)
            return trim(q), trim(u)

        def sub_poly(u, v):
            n = max(len(u), len(v))
            return trim([((u[i] if i < len(u) else 0) - (v[i] if i < len(v) else 0)) % p
                         for i in range(n)])

        def mul_poly(u, v):
            out = [0] * (len(u) + len(v) - 1)
            for i, ui in enumerate(u):
                if ui:
                    for j, vj in enumerate(v):
                        out[i + j] = (out[i + j] + ui * vj) % p
            return trim(out)

        f_poly = [c % p for c in self.f_lo] + [1]
        r0, r1 = f_poly, trim(list(xp))
        if len(r1) == 1 and r1[0] == 0:
            raise ZeroDivisionError("element not a unit mod p")
        t0, t1 = [0], [1]
        while not (len(r1) == 1 and r1[0] == 0):
            q, r = divmod_poly(r0, r1)
            r0, r1 = r1, r
            t0, t1 = t1, sub_poly(t0, mul_poly(q, t1))
        invc = pow(r0[0] % p, p - 2, p)
        t0 = [(c * invc) % p for c in t0]
        res = tuple((t0[i] if i < len(t0) else 0) % p for i in range(m))
        self._inv_cache[key] = res
        return res

    def inv(self, x):
        if not self.is_unit(x):
            raise ZeroDivisionError("Ring.inv called on nonunit")
        b = self._poly_inv_mod_p(x)
        x_ab = self.sub(self.one, self.mul(x, b))
        # b * sum_{j=0}^{e} (1 - x b)^j, Hensel lifting (lifting.tex)
        term = self.one
        acc = self.one
        for _ in range(self.e):
            term = self.mul(term, x_ab)
            acc = self.add(acc, term)
        return self.mul(b, acc)

    def pow(self, x, n):
        if n < 0:
            x = self.inv(x)
            n = -n
        res = self.one
        base = x
        while n > 0:
            if n & 1:
                res = self.mul(res, base)
            n >>= 1
            if n:
                base = self.mul(base, base)
        return res

    def reduce_mod_p(self, x):
        p = self.p
        return tuple(c % p for c in x)


# ---------------------------------------------------------------------------
# Polynomial helpers mod p (for verifying irreducibility of small examples)
# ---------------------------------------------------------------------------

def _p_trim(v, p):
    v = [c % p for c in v]
    while len(v) > 1 and v[-1] == 0:
        v.pop()
    return v


def _p_mod(a, f, p):
    a = _p_trim(a[:], p)
    f = _p_trim(f[:], p)
    invlead = pow(f[-1], p - 2, p)
    while len(a) >= len(f) and not (len(a) == 1 and a[0] == 0):
        d = len(a) - len(f)
        c = (a[-1] * invlead) % p
        for i in range(len(f)):
            a[d + i] = (a[d + i] - c * f[i]) % p
        a = _p_trim(a, p)
    return a


def _p_mulmod(a, b, f, p):
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                out[i + j] = (out[i + j] + ai * bj) % p
    return _p_mod(out, f, p)


def _p_powmod(a, n, f, p):
    res = [1]
    base = _p_mod(a, f, p)
    while n > 0:
        if n & 1:
            res = _p_mulmod(res, base, f, p)
        n >>= 1
        if n:
            base = _p_mulmod(base, base, f, p)
    return res


def _p_gcd(a, b, p):
    a = _p_trim(a[:], p)
    b = _p_trim(b[:], p)
    while not (len(b) == 1 and b[0] == 0):
        r = _p_mod(a, b, p)
        a, b = b, r
    invlead = pow(a[-1], p - 2, p)
    return [(c * invlead) % p for c in a]


def _p_sub(a, b, p):
    n = max(len(a), len(b))
    return _p_trim([((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p
                    for i in range(n)], p)


def is_irreducible_monic(f, p):
    f = _p_trim(f, p)
    n = len(f) - 1
    if n < 1 or f[-1] != 1:
        return False
    x_mod_f = _p_mod([0, 1], f, p)
    for k in range(1, n // 2 + 1):
        xp = _p_powmod([0, 1], p ** k, f, p)
        diff = _p_sub(xp, x_mod_f, p)
        g = _p_gcd(f, diff, p)
        if len(g) != 1:
            return False
    xpn = _p_powmod([0, 1], p ** n, f, p)
    diff = _p_sub(xpn, x_mod_f, p)
    return len(diff) == 1 and diff[0] == 0


def make_ring(p, a, m, f_lo):
    R = Ring(p, a, m, f_lo)
    f = [c % p for c in f_lo] + [1]
    check(is_irreducible_monic(f, p), f"f irreducible mod {p}: {f}")
    return R


# Canonical lifted nodes: all p^m - 1 nonzero residues, coefficients in [0,p).
def all_nodes(R):
    out = []
    for idx in range(1, R.p ** R.m):
        t = idx
        digs = []
        for _ in range(R.m):
            digs.append(t % R.p)
            t //= R.p
        out.append(tuple(digs))
    return out


def nodes_for(R, N):
    total = R.p ** R.m - 1
    if N > total:
        raise ValueError(f"need {N} nodes but only {total} nonzero residues")
    out = []
    for idx in range(1, N + 1):
        t = idx
        digs = []
        for _ in range(R.m):
            digs.append(t % R.p)
            t //= R.p
        out.append(tuple(digs))
    return out


# ---------------------------------------------------------------------------
# Valuation and series helpers
# ---------------------------------------------------------------------------

def vp(R, x):
    """v_p(x) in {0,...,a-1} for nonzero x; a (=e+1) for x=0."""
    a = R.a
    if R.is_zero(x):
        return a
    p = R.p
    pv = p
    for v in range(1, a + 1):
        if not all(c % pv == 0 for c in x):
            return v - 1
        pv *= p
    return a


def vp_cost(R, x):
    """Return (v_p(x), conservative coordinate-divisibility check count)."""
    a = R.a
    p = R.p
    if R.is_zero(x):
        return a, a * R.m
    v = 0
    pv = p
    for level in range(1, a + 1):
        if all(c % pv == 0 for c in x):
            v = level
            pv *= p
        else:
            break
    # v successful levels and one failed level (v <= a-1 for nonzero)
    return v, (v + 1) * R.m


def vp_scalar(R, w):
    """v_p of a scalar integer weight acting on R (w mod M)."""
    w %= R.M
    if w == 0:
        return R.a
    v = 0
    p = R.p
    while w % p == 0:
        w //= p
        v += 1
    return v


def eval_series(R, coeffs, lam):
    """Horner evaluation of an ordinary polynomial/series at scalar lam."""
    acc = R.zero
    for c in reversed(coeffs):
        acc = R.add(R.mul(acc, lam), c)
    return acc


def linear_series(R, c, K):
    """U(t) = 1 + c t, padded to degree K; U(0)=1 unit series."""
    coeffs = [R.one, c] + [R.zero] * max(0, K - 1)
    return coeffs[:K + 1]


def base_with_value_at(R, lam0, target, K):
    """U(t)=1+c t with U(lam0)=target exactly (lam0 must be a unit)."""
    c = R.mul(R.sub(target, R.one), R.inv(lam0))
    return linear_series(R, c, K)


# ---------------------------------------------------------------------------
# Node-level analyzer: direct enumeration vs valuation predictions
# ---------------------------------------------------------------------------

def analyze_case(name, R, bases, domain, nodes, verbose="interesting", note="",
                 bounds=None):
    """
    domain: list of dicts with
        'P': tuple of unshifted exponent values (one per base),
        'E': explicit unit-monomial exponent (integer, may be negative only if
             called on a node-only signed expression),
        'w': scalar cleared weight (integer; reduced mod M in ring arithmetic).
    bases: list of coefficient lists (low->high in t) for the shifted unit series.
    nodes: list of scalar nodes lambda in R (distinct nonzero residues).
    bounds: optional (l, u) lists of C9-1 bounds over the FULL evaluated domain
        (required when domain is a support subset, so shifts s_i stay the global
        C9-1 shifts).  If omitted, bounds are computed from the supplied domain.
    All exponents P are shifted by C9-1 s_i = max(0,1-l_i), so k_i = P_i+s_i >= 1.
    """
    a = R.a
    r = len(bases)
    D = len(domain)
    N = len(nodes)
    # bounds from full domain (supplied explicitly for support-only fixtures)
    P_lists = [[d["P"][i] for d in domain] for i in range(r)]
    if bounds is None:
        l = [min(vals) for vals in P_lists]
        u = [max(vals) for vals in P_lists]
        bounds_from_supplied = True
    else:
        l = list(bounds[0])
        u = list(bounds[1])
        bounds_from_supplied = False
    s = [max(0, 1 - li) for li in l]
    m_low = [l[i] + s[i] for i in range(r)]
    check(len(l) == r and len(u) == r, f"{name}: bounds length r")
    check(all(l[i] <= min(P_lists[i]) and max(P_lists[i]) <= u[i] for i in range(r)),
          f"{name}: supplied bounds enclose supplied domain")
    check(all(x >= 1 for x in m_low), f"{name}: C9-1 shifted exponents positive")
    check(all(m_low[i] == max(l[i], 1) for i in range(r)), f"{name}: min C9-bound = max(l,1)")

    # expand domain with shifted k tuple
    entries = []
    for d in domain:
        k = tuple(d["P"][i] + s[i] for i in range(r))
        check(all(x >= 1 for x in k), f"{name}: shifted k >= 1")
        entries.append({
            "P": d["P"], "k": k, "E": d["E"], "w": d["w"],
            "wv": vp_scalar(R, d["w"]),
        })
    K_dom = [tuple(e["k"][i] for e in entries) for i in range(r)]
    min_k = [min(K_dom[i]) for i in range(r)]
    max_k = [max(K_dom[i]) for i in range(r)]
    check(all(min_k[i] >= m_low[i] for i in range(r)), f"{name}: min k >= C9 lower bound")
    if bounds_from_supplied:
        check(all(min_k[i] == m_low[i] for i in range(r)), f"{name}: min k equals l+s")
    else:
        check(all(max(P_lists[i]) <= u[i] for i in range(r)), f"{name}: max P <= u")

    w_min_dom = min(e["wv"] for e in entries)

    # powers needed
    k_values = [sorted(set(e["k"][i] for e in entries)) for i in range(r)]
    E_values = sorted(set(e["E"] for e in entries))

    records = []
    coord_checks_total = 0
    base_node_tests = 0

    for lam in nodes:
        bvals = [eval_series(R, bases[i], lam) for i in range(r)]
        vvals = []
        for bv in bvals:
            v, ch = vp_cost(R, bv)
            vvals.append(v)
            coord_checks_total += ch
            base_node_tests += 1
        # caches
        bpows = {}
        for i in range(r):
            bpows[i] = {k: R.pow(bvals[i], k) for k in k_values[i]}
        lamE = {E: R.pow(lam, E) for E in E_values}

        term_zero_preds = []
        term_zero_direct = []
        term_vals = []
        node_val = R.zero
        term_val_sums = []
        for e in entries:
            s_val = e["wv"] + sum(vvals[i] * e["k"][i] for i in range(r))
            term_val_sums.append(s_val)
            pred_zero = (s_val >= a)
            term_zero_preds.append(pred_zero)
            t = R.smul(e["w"], lamE[e["E"]])
            for i in range(r):
                t = R.mul(t, bpows[i][e["k"][i]])
            term_vals.append(t)
            direct_zero = R.is_zero(t)
            term_zero_direct.append(direct_zero)
            # exactness of GR product valuation criterion
            check(pred_zero == direct_zero, f"{name}: term zero criterion exact")
            if not direct_zero:
                check(vp(R, t) == s_val, f"{name}: nonzero term valuation additive")
            node_val = R.add(node_val, t)
        actual_zero = R.is_zero(node_val)
        actual_all_terms_zero = all(term_zero_direct)
        pred_all_terms_zero = all(term_zero_preds)
        check(pred_all_terms_zero == actual_all_terms_zero,
              f"{name}: predicted all-terms-zero equals direct")
        if actual_all_terms_zero:
            check(actual_zero, f"{name}: all terms zero implies node zero")

        # Lower-bound variants
        LB_ind_base = sum(vvals[i] * m_low[i] for i in range(r))
        LB_ind_w = w_min_dom + LB_ind_base
        LB_exact_base = min(sum(vvals[i] * e["k"][i] for i in range(r)) for e in entries)
        LB_exact_w = min(term_val_sums)

        pred = {
            "ind_base": LB_ind_base >= a,
            "ind_weight": LB_ind_w >= a,
            "exact_base": LB_exact_base >= a,
            "exact_weight": LB_exact_w >= a,
        }
        # soundness assertions
        if pred["ind_base"]:
            check(actual_zero, f"{name}: ind_base sound")
        if pred["ind_weight"]:
            check(actual_zero, f"{name}: ind_weight sound")
        if pred["exact_base"]:
            check(actual_zero, f"{name}: exact_base sound")
        if pred["exact_weight"]:
            check(actual_zero, f"{name}: exact_weight sound")
        check((LB_ind_base <= LB_exact_base),
              f"{name}: individual base bound <= exact base min")
        check((LB_ind_w <= LB_exact_w),
              f"{name}: individual weight bound <= exact weight min")

        nonunit_bases = [i for i in range(r) if vvals[i] > 0]
        zero_terms = sum(1 for z in term_zero_direct if z)
        rec = {
            "lam": lam, "bvals": bvals, "vvals": vvals,
            "node_val": node_val, "actual_zero": actual_zero,
            "actual_all_terms_zero": actual_all_terms_zero,
            "pred_all_terms_zero": pred_all_terms_zero,
            "zero_terms": zero_terms, "D": D,
            "partial_vanish": (0 < zero_terms < D),
            "LB": {
                "ind_base": LB_ind_base, "ind_weight": LB_ind_w,
                "exact_base": LB_exact_base, "exact_weight": LB_exact_w,
            },
            "pred": pred,
            "nonunit_bases": nonunit_bases,
            "unit_bases": len(nonunit_bases) == 0,
        }
        records.append(rec)

    # aggregate counts
    variants = ["ind_base", "ind_weight", "exact_base", "exact_weight"]
    pred_counts = {v: sum(1 for r_ in records if r_["pred"][v]) for v in variants}
    false_pos = {v: 0 for v in variants}
    missed_actual = {v: 0 for v in variants}
    for rec in records:
        for v in variants:
            if rec["pred"][v] and not rec["actual_zero"]:
                false_pos[v] += 1
            if rec["actual_zero"] and not rec["pred"][v]:
                missed_actual[v] += 1
    actual_zero_nodes = sum(1 for rec in records if rec["actual_zero"])
    actual_all_zero = sum(1 for rec in records if rec["actual_all_terms_zero"])
    partial_nodes = sum(1 for rec in records if rec["partial_vanish"])
    nonunit_nodes = sum(1 for rec in records if rec["nonunit_bases"])
    unit_nodes = N - nonunit_nodes
    zero_term_slots = sum(rec["zero_terms"] for rec in records)
    total_slots = N * D

    # soundness summary: zero false positives for every exact valid variant
    for v in variants:
        check(false_pos[v] == 0, f"{name}: no false positives for {v}")

    stats = {
        "name": name, "note": note, "N": N, "r": r, "D": D, "a": a, "M": R.M,
        "Bmod": R.p ** R.m, "l": l, "u": u, "s": s, "m_low": m_low,
        "min_k": min_k, "max_k": max_k, "w_min_dom": w_min_dom,
        "records": records, "pred_counts": pred_counts,
        "false_pos": false_pos, "missed_actual": missed_actual,
        "actual_zero": actual_zero_nodes,
        "actual_all_zero": actual_all_zero,
        "partial_nodes": partial_nodes,
        "nonunit_nodes": nonunit_nodes, "unit_nodes": unit_nodes,
        "zero_term_slots": zero_term_slots, "total_slots": total_slots,
        "coord_checks": coord_checks_total, "base_node_tests": base_node_tests,
    }

    # ---- print concise summary ----
    print(f"\n--- {name} {('- ' + note) if note else ''} ---")
    print(f"  ring R=GR({R.M},{R.m}) (p={R.p}, a={R.a}={R.e}+1, e={R.e}), "
          f"field nonzero residues={R.p**R.m - 1}; nodes={N}; bases r={r}; domain/support points D={D}")
    print(f"  bounds per base: l={l}, u={u}, C9-1 s={s} (lower m_i={m_low}); shifted k in "
          f"supplied domain {[(min_k[i], max_k[i]) for i in range(r)]}; min term weight v_p={w_min_dom}")
    print("  predicted zero nodes: " + ", ".join(f"{v}={pred_counts[v]}" for v in variants)
          + f"; actual zero nodes={actual_zero_nodes} (all-terms-zero={actual_all_zero}); "
            f"false positives=0 by assertions; missed actual zeros: "
          + ", ".join(f"{v}={missed_actual[v]}" for v in variants))
    print(f"  nonunit-base nodes={nonunit_nodes}/{N}, unit-base nodes={unit_nodes}/{N}; "
          f"zero term slots={zero_term_slots}/{total_slots}; "
          f"nodes with partial term-subset vanishing={partial_nodes}/{N}")
    print(f"  valuation overhead: base-node tests={base_node_tests}, "
          f"coordinate mod checks (upper count)={coord_checks_total}")
    if verbose != "none":
        shown = 0
        for rec in records:
            interesting = (bool(rec["nonunit_bases"]) or rec["actual_zero"]
                           or any(rec["pred"].values()))
            if verbose != "all" and not interesting:
                continue
            if shown >= 8 and verbose != "all":
                break
            shown += 1
            pv = rec["pred"]
            pred_str = ",".join(k for k, val in pv.items() if val) or "none"
            print(f"    lam={rec['lam']}: v_p(base)={rec['vvals']}, "
                  f"LB(ind_b,ind_w,ex_b,ex_w)="
                  f"({rec['LB']['ind_base']},{rec['LB']['ind_weight']},"
                  f"{rec['LB']['exact_base']},{rec['LB']['exact_weight']}), "
                  f"pred=[{pred_str}], zero_terms={rec['zero_terms']}/{D}, "
                  f"node_val={rec['node_val']}, actual_zero={rec['actual_zero']}")
        if verbose != "all" and sum(1 for rec in records
                                    if bool(rec["nonunit_bases"]) or rec["actual_zero"]
                                    or any(rec["pred"].values())) > shown:
            print(f"    ... ({shown} interesting nodes shown)")
    return stats


# ===========================================================================
section("SECTION 1. Algebra: valuations and nilpotence in GR(p^a,2), p=2,3,5; a=2,3,4")
# ===========================================================================

f_lo_m2 = {2: [1, 1], 3: [1, 0], 5: [2, 0]}   # X^2+X+1, X^2+1, X^2+2
swEEP_cases = 0
for p in (2, 3, 5):
    for a in (2, 3, 4):
        R = make_ring(p, a, 2, f_lo_m2[p])
        nodes = all_nodes(R)
        lam0 = nodes[0]  # canonical lift of a chosen nonzero residue, e.g. (1,0)
        # sanity: R is local/GR: zero is only element nonunit with no unit factor;
        # test generated elements across all valuations.
        for v in range(0, a):
            target = R.from_int(p ** v)  # nonzero with valuation v (p^v; v=0 -> 1)
            U = base_with_value_at(R, lam0, target, K=2)
            vals = [eval_series(R, U, lam) for lam in nodes]
            vps = [vp(R, x) for x in vals]
            check(vps[0] == v, f"controlled valuation p={p},a={a},v={v} at lam0")
            check(all(x == 0 for x in vps[1:]), f"other nodes unit p={p},a={a},v={v}")
            check(all(R.is_unit(x) for x in vals[1:]), "other node values units")
            # nilpotence criterion on the controlled node value
            x = vals[0]
            for k in range(1, a + 3):
                xk = R.pow(x, k)
                should_zero = (v >= 1 and k * v >= a)
                check(R.is_zero(xk) == should_zero,
                      f"nilpotence iff kv>=a p={p},a={a},v={v},k={k}")
                if should_zero and k == (a + v - 1) // v:
                    # boundary equality kv=a -> zero; previous power nonzero (if k>1)
                    if k > 1:
                        check(not R.is_zero(R.pow(x, k - 1)),
                              f"boundary previous power nonzero p={p},a={a},v={v}")
                if (not should_zero) and v >= 1 and k * v == a - 1:
                    check((not R.is_zero(xk)) and vp(R, xk) == a - 1,
                          f"kv=a-1 nonzero valuation a-1 p={p},a={a},v={v}")
            # strict-threshold control: kv > a misses kv=a boundary
            if v >= 1:
                k_star = (a + v - 1) // v
                check(k_star * v >= a, "ceil(a/v)*v >= a")
                check(R.is_zero(R.pow(x, k_star)), "threshold boundary zero")
            # zero target (v=a)
            Uz = base_with_value_at(R, lam0, R.zero, K=2)
            check(R.is_zero(eval_series(R, Uz, lam0)), "zero target achieved")
            check(vp(R, eval_series(R, Uz, lam0)) == a, "v_p(0)=a convention")
            check(all(R.is_zero(R.pow(eval_series(R, Uz, lam0), k)) for k in (1, 2, a)),
                  "0^k=0 for k>=1")
            swEEP_cases += 1
        print(f"  p={p}, a={a}, M={R.M}, GR({R.M},2): controlled valuations 0..{a-1} "
              f"across {len(nodes)} nodes; threshold kv>=a verified for all k tested")
print(f"  Total generated (p,a,v) controlled base families: {swEEP_cases}")

# Explicit controlled roots / lifted polynomials mod p^a (e.g. b(X)=p^v * unit mod p^a)
print("\n  Lifted polynomial examples with controlled roots (power-basis coefficients):")
for p, a in ((2, 4), (3, 3), (5, 2)):
    R = make_ring(p, a, 2, f_lo_m2[p])
    nodes = all_nodes(R)
    lam0 = nodes[0]
    for v in range(1, a):
        U = base_with_value_at(R, lam0, R.smul(p ** v, R.from_int(1 + p)), K=2)
        val = eval_series(R, U, lam0)
        # coefficient u1 of U: root condition U(lam0) = p^v*(1+p)
        print(f"    p={p},a={a},v={v}: lam0={lam0}, U(lam0)={val}, v_p={vp(R,val)}, "
              f"U(lam0)^ceil(a/v)={R.pow(val,(a+v-1)//v)}; "
              f"all other nodes units={all(R.is_unit(eval_series(R,U,l)) for l in nodes[1:])}")
        check(R.is_zero(R.pow(val, (a + v - 1) // v)), "controlled root nilpotent at ceil(a/v)")

# ===========================================================================
section("SECTION 2. Toy shifted-base node cases (p=2,3,5; a=2,3,4)")
# ===========================================================================

# ---------------------------------------------------------------------------
# T1: positive valuation but exponent too small; l=0 lower bound (unshifted min 0)
# ---------------------------------------------------------------------------
R_T1 = make_ring(3, 3, 2, f_lo_m2[3])   # GR(27,2)
nodes_T1 = all_nodes(R_T1)
lam0_T1 = nodes_T1[0]                   # (1,0)
U_T1 = base_with_value_at(R_T1, lam0_T1, R_T1.from_int(3), K=2)  # U(lam0)=3, v=1
# domain P in {0,1}: l=0, u=1, s=1, shifted k=P+1 in {1,2}
dom_T1 = [{"P": (0,), "E": 0, "w": 1}, {"P": (1,), "E": 0, "w": 1}]
# direct terms at lam0: U^0 (unshifted,=1 nonzero), and U^1=3, U^2=9 (nonzero mod27)
check(R_T1.eq(R_T1.pow(eval_series(R_T1, U_T1, lam0_T1), 0), R_T1.one),
      "unshifted exponent 0 gives 1, not 0")
check(not R_T1.is_zero(R_T1.pow(eval_series(R_T1, U_T1, lam0_T1), 1)), "U^1 nonzero")
check(not R_T1.is_zero(R_T1.pow(eval_series(R_T1, U_T1, lam0_T1), 2)), "U^2=9 nonzero")
check(min(d["P"][0] for d in dom_T1) == 0, "T1 unshifted lower bound l=0 occurs")
print(f"  unshifted P min=0: U(lam0)^0={R_T1.pow(eval_series(R_T1,U_T1,lam0_T1),0)} != 0; "
      f"U(lam0)^1={R_T1.pow(eval_series(R_T1,U_T1,lam0_T1),1)} (v=1); "
      f"U(lam0)^2={R_T1.pow(eval_series(R_T1,U_T1,lam0_T1),2)} (v=2); threshold a=3")
stats_T1 = analyze_case(
    "T1 positive valuation, exponent too small, l=0 (s=1)",
    R_T1, [U_T1], dom_T1, nodes_T1, verbose="interesting",
    note="v=1, k in {1,2}, threshold a=3; no term/node can vanish; P=0 occurs"
)
check(stats_T1["actual_zero"] == 0, "T1 no zero nodes expected")
check(stats_T1["pred_counts"]["exact_weight"] == 0, "T1 predicts no zero nodes")

# ---------------------------------------------------------------------------
# T2: lower exponent zero + partial subset vanishing; node itself nonzero
# ---------------------------------------------------------------------------
R_T2 = R_T1
lam0_T2 = lam0_T1
U_T2 = U_T1  # v=1 at lam0
# domain z=0,1,2 with P=z: l=0,u=2,s=1,k=z+1 in {1,2,3}
dom_T2 = [{"P": (z,), "E": 0, "w": 1} for z in (0, 1, 2)]
stats_T2 = analyze_case(
    "T2 lower exponent 0, partial term-subset vanishing",
    R_T2, [U_T2], dom_T2, nodes_T1, verbose="interesting",
    note="P=z in {0,1,2}: l=0, s=1, k in {1,2,3}; k=1,2 survive, k=3 vanishes (val3=a); node value 12 != 0"
)
check(min(d["P"][0] for d in dom_T2) == 0, "T2 unshifted lower bound l=0 occurs")
check(stats_T2["m_low"] == [1], "T2 C9-1 shifted lower bound is 1")
rec_nonunit_T2 = [r for r in stats_T2["records"] if r["vvals"][0] == 1][0]
check(rec_nonunit_T2["zero_terms"] == 1, "T2 one of three terms vanishes at lam0")
check(not rec_nonunit_T2["actual_zero"], "T2 node value itself nonzero")
check(not rec_nonunit_T2["pred"]["ind_base"], "T2 whole-node base bound does not vanish")
check(not rec_nonunit_T2["pred"]["exact_weight"], "T2 whole-node exact bound does not vanish")

# ---------------------------------------------------------------------------
# T3: whole node vanished by one base, boundary k*v = a (non-strict threshold)
# ---------------------------------------------------------------------------
R_T3 = make_ring(2, 4, 2, f_lo_m2[2])   # GR(16,2)
nodes_T3 = all_nodes(R_T3)
lam0_T3 = nodes_T3[0]
U_T3 = base_with_value_at(R_T3, lam0_T3, R_T3.from_int(2), K=2)  # v=1
# domain P in {4,5}: l=4>=1 => s=0, k=P; min k=4, kv=4=a exactly
dom_T3 = [{"P": (4,), "E": 0, "w": 1}, {"P": (5,), "E": 0, "w": 1}]
stats_T3 = analyze_case(
    "T3 whole node zero, boundary kv=a, l>=1 so s=0",
    R_T3, [U_T3], dom_T3, nodes_T3, verbose="interesting",
    note="v=1, k in {4,5}, a=4; kv>=a non-strict proves node zero"
)
check(stats_T3["pred_counts"]["ind_base"] == 1, "T3 C9-1 bound proves node zero")
check(stats_T3["actual_zero"] == 1, "T3 actual zero node count 1")
# kv=3 (below boundary) is nonzero p^3=8 in GR(16,2)
check(not R_T3.is_zero(R_T3.pow(eval_series(R_T3, U_T3, lam0_T3), 3)),
      "T3 power k=3 nonzero (below boundary)")

# ---------------------------------------------------------------------------
# T4a/T4b: multiple bases nilpotent in combination; each factor alone nonzero
# ---------------------------------------------------------------------------
R_T4a = make_ring(3, 2, 2, f_lo_m2[3])   # GR(9,2), a=2
nodes_T4a = all_nodes(R_T4a)
lam0_T4a = nodes_T4a[0]
# two distinct bases both valuation 1 at lam0
tgt1 = R_T4a.from_int(3)
tgt2 = R_T4a.from_int(6)  # 3*2, v=1, distinct nonzero nonunit
U4a_1 = base_with_value_at(R_T4a, lam0_T4a, tgt1, K=2)
U4a_2 = base_with_value_at(R_T4a, lam0_T4a, tgt2, K=2)
dom_T4a = [{"P": (0, 0), "E": 0, "w": 1}]  # s=(1,1), k=(1,1)
stats_T4a = analyze_case(
    "T4a two nonunit bases combined (a=2)",
    R_T4a, [U4a_1, U4a_2], dom_T4a, nodes_T4a, verbose="interesting",
    note="v1=v2=1, k1=k2=1: each v*k=1<a=2 nonzero, sum=2>=a zero"
)
check(stats_T4a["pred_counts"]["exact_base"] == 1, "T4a combined exact proves node zero")
check(stats_T4a["actual_zero"] == 1, "T4a actual zero nodes 1")
# individual powers nonzero, product zero
b1 = eval_series(R_T4a, U4a_1, lam0_T4a)
b2 = eval_series(R_T4a, U4a_2, lam0_T4a)
check(not R_T4a.is_zero(b1) and not R_T4a.is_zero(b2), "T4a each base nonzero at node")
check(R_T4a.is_zero(R_T4a.mul(b1, b2)), "T4a product of two nonunits zero mod 9")
# individual-base nilpotence tests false:
check(not (vp(R_T4a, b1) * 1 >= R_T4a.a), "T4a base1 alone below threshold")
check(not (vp(R_T4a, b2) * 1 >= R_T4a.a), "T4a base2 alone below threshold")

R_T4b = make_ring(2, 3, 2, f_lo_m2[2])   # GR(8,2), a=3
nodes_T4b = all_nodes(R_T4b)
lam0_T4b = nodes_T4b[0]
Xb = (0, 1)
# three distinct valuation-1 targets: 2*1=2, 2*(1+X)=2+2X, 2*(1+2? unit with X^2?) use 2*(1+X+X^2?) in F4; F4 has elements 0,1,X,X+1
targs = [
    R_T4b.from_int(2),
    R_T4b.mul(R_T4b.from_int(2), R_T4b.from_coords((1, 1))),       # 2+2X
    R_T4b.mul(R_T4b.from_int(2), R_T4b.from_coords((0, 1))),       # 2X
]
vps_targs = [vp(R_T4b, t) for t in targs]
check(vps_targs == [1, 1, 1], "T4b three targets valuation 1")
check(len(set(targs)) == 3, "T4b distinct targets")
U4b = [base_with_value_at(R_T4b, lam0_T4b, t, K=2) for t in targs]
dom_T4b = [{"P": (0, 0, 0), "E": 0, "w": 1}]  # s=(1,1,1), k=(1,1,1)
stats_T4b = analyze_case(
    "T4b three nonunit bases combined (a=3)",
    R_T4b, U4b, dom_T4b, nodes_T4b, verbose="interesting",
    note="v_i=1,k_i=1: individual and pairwise v*k < 3, triple sum=3 zero"
)
check(stats_T4b["pred_counts"]["exact_base"] == 1, "T4b combined proves node zero")
check(stats_T4b["actual_zero"] == 1, "T4b actual zero nodes 1")
bvals = [eval_series(R_T4b, U4b[i], lam0_T4b) for i in range(3)]
check(all(not R_T4b.is_zero(R_T4b.mul(bvals[i], bvals[j]))
          for i in range(3) for j in range(i + 1, 3)), "T4b pairs nonzero")
check(R_T4b.is_zero(R_T4b.mul(R_T4b.mul(bvals[0], bvals[1]), bvals[2])),
      "T4b triple product zero")

# ---------------------------------------------------------------------------
# T5: exact domain extrema beat individual C9-1 lower bounds (correlated minima)
# ---------------------------------------------------------------------------
R_T5 = make_ring(2, 4, 2, f_lo_m2[2])   # GR(16,2), a=4
nodes_T5 = all_nodes(R_T5)
lam0_T5 = nodes_T5[0]
U5_1 = base_with_value_at(R_T5, lam0_T5, R_T5.from_int(2), K=2)   # v=1
U5_2 = base_with_value_at(R_T5, lam0_T5, R_T5.from_int(6), K=2)   # 6=2*3 v=1
# P1 in {0,2}, P2 in {2,0}; both l=0,u=2,s=1; k=(1,3) and (3,1)
dom_T5 = [
    {"P": (0, 2), "E": 0, "w": 1},
    {"P": (2, 0), "E": 0, "w": 1},
]
stats_T5 = analyze_case(
    "T5 exact domain extrema beat individual bounds",
    R_T5, [U5_1, U5_2], dom_T5, nodes_T5, verbose="all",
    note="individual m1=m2=1 => LB_ind=2<4; exact min at each point v1k1+v2k2=4>=4"
)
rec_T5 = [r for r in stats_T5["records"] if r["vvals"] == [1, 1]][0]
check(rec_T5["LB"]["ind_base"] == 2, "T5 individual base bound equals 2")
check(rec_T5["LB"]["exact_base"] == 4, "T5 exact base min equals 4")
check(rec_T5["pred"]["ind_base"] is False, "T5 individual base bound misses")
check(rec_T5["pred"]["exact_base"] is True, "T5 exact base bound proves zero")
check(stats_T5["actual_zero"] == 1, "T5 actual zero nodes 1")
# note: exact full-domain bound and support min coincide here (support=domain)

# ---------------------------------------------------------------------------
# T6: unit nodes never certified by p-adic valuation; cancellation may still zero
# ---------------------------------------------------------------------------
R_T6 = make_ring(5, 3, 2, f_lo_m2[5])   # GR(125,2), a=3, 24 nodes
nodes_T6 = all_nodes(R_T6)
# base U(t)=1 + p t = 1+5t: U(lam) == 1 mod 5, unit at every node
U_T6_unit = linear_series(R_T6, R_T6.from_int(5), K=2)
dom_T6 = [{"P": (0,), "E": 0, "w": 1}, {"P": (1,), "E": 0, "w": 1},
          {"P": (2,), "E": 0, "w": 2}]
stats_T6 = analyze_case(
    "T6 unit base at all nodes, large exponents",
    R_T6, [U_T6_unit], dom_T6, nodes_T6, verbose="none",
    note="v=0 at every node: v*k=0 for all k; no term zero; unit powers nonzero"
)
check(stats_T6["nonunit_nodes"] == 0, "T6 all nodes bases unit")
check(stats_T6["actual_zero"] == 0, "T6 all node values nonzero")
check(stats_T6["pred_counts"]["exact_weight"] == 0, "T6 predicts no zero nodes")
check(stats_T6["actual_all_zero"] == 0, "T6 no all-term-zero node")

# T6b cancellation at unit node: exact zero node but valuation test cannot see it
dom_T6b = [{"P": (0,), "E": 0, "w": 1}, {"P": (0,), "E": 0, "w": -1}]
# weights +1 and -1, same exponent/base -> sum identically zero; U unit at all nodes
R_T6b = make_ring(5, 2, 2, f_lo_m2[5])   # GR(25,2), a=2, 24 nodes
nodes_T6b = all_nodes(R_T6b)
U_T6b = linear_series(R_T6b, R_T6b.from_int(1), K=2)  # 1+t, units at all nodes?
# 1+lam mod 5 could vanish at lam=-1 = (4,0); use 1+5t to be unit at all nodes
U_T6b = linear_series(R_T6b, R_T6b.from_int(5), K=2)
stats_T6b = analyze_case(
    "T6b unit base + exact cancellation (missed actual zeros)",
    R_T6b, [U_T6b], dom_T6b, nodes_T6b, verbose="none",
    note="terms are +U and -U, cancel at every node; valuation LB=0; 24 actual zero nodes missed"
)
check(stats_T6b["nonunit_nodes"] == 0, "T6b bases unit at all nodes")
check(stats_T6b["actual_zero"] == 24, "T6b 24 actual zero nodes by cancellation")
check(stats_T6b["actual_all_zero"] == 0, "T6b no individual term vanishes")
check(stats_T6b["pred_counts"]["exact_weight"] == 0, "T6b valuation predicts 0 zero nodes")

# ===========================================================================
section("SECTION 3. Negative controls")
# ===========================================================================

# N1: wrong thresholds (mod p^(a-1) vs mod p^a; strict > a vs >= a)
print("\n--- N1: wrong threshold controls ---")
wrong_lower_fp = 0
wrong_strict_fn = 0
wrong_details = []
for p in (2, 3, 5):
    for a in (2, 3, 4):
        R = make_ring(p, a, 2, f_lo_m2[p])
        lam0 = all_nodes(R)[0]
        for v in range(1, a):
            # boundary-below: choose k with k*v = a-1 if possible (take k=(a-1)/v when divisible)
            if (a - 1) % v == 0:
                k_below = (a - 1) // v
                U = base_with_value_at(R, lam0, R.from_int(p ** v), K=2)
                x = eval_series(R, U, lam0)
                xk = R.pow(x, k_below)
                actual_zero = R.is_zero(xk)
                pred_wrong_lower = (k_below * v >= a - 1)  # modulus p^{a-1} threshold
                pred_strict = (k_below * v > a)            # too strict
                check((not actual_zero) and vp(R, xk) == a - 1,
                      f"wrong-lower actual nonzero p={p},a={a},v={v},k={k_below}")
                if pred_wrong_lower and not actual_zero:
                    wrong_lower_fp += 1
                if (not pred_strict) and actual_zero:
                    wrong_strict_fn += 1
                wrong_details.append((p, a, v, k_below, actual_zero, pred_wrong_lower, pred_strict))
            # exact boundary k*v = a if divisible
            if a % v == 0:
                k_bd = a // v
                U = base_with_value_at(R, lam0, R.from_int(p ** v), K=2)
                x = eval_series(R, U, lam0)
                xk = R.pow(x, k_bd)
                actual_zero = R.is_zero(xk)
                pred_strict = (k_bd * v > a)  # strict > a misses equality
                check(actual_zero, f"boundary actual zero p={p},a={a},v={v},k={k_bd}")
                if (not pred_strict) and actual_zero:
                    wrong_strict_fn += 1
print(f"  wrong lower threshold kv >= a-1 (mod p^(a-1) instead of p^a): "
      f"{wrong_lower_fp} false-positive node predictions on boundary samples")
print(f"  wrong strict threshold kv > a: {wrong_strict_fn} false-negative (missed true-zero) "
      f"boundary predictions on boundary samples")
check(wrong_lower_fp > 0, "wrong lower threshold produces false positives")
check(wrong_strict_fn > 0, "wrong strict threshold undercounts true zeros")
# concrete mod 9 example: Z/9, 3^2=0 but 3^1 != 0 (threshold kv>=2 vs kv>=1)
R9 = make_ring(3, 2, 1, [0])
lam9 = (1,)
U9 = base_with_value_at(R9, lam9, R9.from_int(3), K=1)
x9 = eval_series(R9, U9, lam9)       # 3 in Z/9
check(x9 == (3,) and (not R9.is_zero(x9)) and R9.is_zero(R9.pow(x9, 2)),
      "mod 9 example: 3^1 nonzero, 3^2=0")
print(f"  concrete: in Z/9, U(1)=3, v=1, a=2: k=1 gives 3 != 0 (wrong threshold kv>=1 "
      f"would predict zero); k=2 gives 0 (correct kv>=2)")

# N2: nonunit inversion / node-level undo controls
print("\n--- N2: nonunit inversion controls ---")
R_n2 = make_ring(3, 3, 1, [0])  # Z/27Z
lam_n2 = (2,)                    # -1 mod 3
U_n2 = base_with_value_at(R_n2, lam_n2, R_n2.from_int(3), K=2)  # U(-1)=3 v1
U_n2_prime = [R_n2.one, R_n2.neg(U_n2[1])]  # 1 - c t (inverse series mod t^2)
x_n2 = eval_series(R_n2, U_n2, lam_n2)
xp_n2 = eval_series(R_n2, U_n2_prime, lam_n2)
check((not R_n2.is_unit(x_n2)) and (not R_n2.is_zero(x_n2)), "N2 node value nonzero nonunit")
inv_raised = False
try:
    R_n2.inv(x_n2)
except ZeroDivisionError:
    inv_raised = True
check(inv_raised, "N2 Ring.inv raises on nonunit node value")
pow_neg_raised = False
try:
    R_n2.pow(x_n2, -1)
except ZeroDivisionError:
    pow_neg_raised = True
check(pow_neg_raised, "N2 negative node exponent raises on nonunit")
prod_n2 = R_n2.mul(x_n2, xp_n2)
check(prod_n2 != R_n2.one, "N2 U(lam)*U'(lam) != 1 at node")
print(f"  R=Z/27, lam=2: U(lam)={x_n2} unit={R_n2.is_unit(x_n2)}; inv raises={inv_raised}; "
      f"U'(lam)={xp_n2}; U(lam)*U'(lam)={prod_n2} != 1")
print("  => node values cannot be inverted or undone by U'(lam)^s at nonunit nodes;")
print("     valuation/nilpotence only uses positive powers.")

# N3: off-support cancellation broken by side-dependent shifts
print("\n--- N3: off-support cancellation negative control ---")
R_n3 = make_ring(3, 3, 1, [0])  # Z/27Z
lam_n3 = (2,)                   # node -1 mod 3
U_n3 = base_with_value_at(R_n3, lam_n3, R_n3.from_int(3), K=2)  # v=1; threshold k>=3
# domain P in {2,3}; common shift s=0 (strict positivity P>=2); malformed s'=-1 also valid (P-1>=1)
# support point S: P=2, indA=1,indB=0, chi=+1, E=0
# off-support pair O: P=3, indA=1,indB=1, chi=0, E=-1 (negative E at node only)
# Common shift s=0: both sides at O use exponent 3 -> U^3=0 -> residual 0; full=sideA-sideB=U_S^2
# Malformed side B shift s'=-1: O sideB exponent 2 -> nonzero residual -U^2 * lam^{-1}
Uval = eval_series(R_n3, U_n3, lam_n3)
check(R_n3.is_zero(R_n3.pow(Uval, 3)), "N3 U^3=0 at node")
check(not R_n3.is_zero(R_n3.pow(Uval, 2)), "N3 U^2 != 0 at node")
lam_inv = R_n3.inv(lam_n3)
# Common shift
term_S = R_n3.pow(Uval, 2)  # P=2 + s=0
# off-support side A and B both P=3 -> exponent3 -> zero
sideA_common = term_S
sideB_common = R_n3.zero
full_common = R_n3.sub(sideA_common, sideB_common)
support_only = term_S
check(R_n3.eq(full_common, support_only), "N3 common shift off-support cancels exactly")
# Malformed side B shift s' = -1: off-support B P=3 -> exponent2 nonzero, multiplied by lam^{-1}
term_O_B_mal = R_n3.mul(R_n3.pow(Uval, 2), lam_inv)
sideB_mal = term_O_B_mal
full_mal = R_n3.sub(sideA_common, sideB_mal)
residual_mal = R_n3.sub(sideA_common, full_mal)  # == sideB_mal nonzero
check(not R_n3.is_zero(residual_mal), "N3 side-dependent shift leaves nonzero off-support residual")
check(not R_n3.eq(full_mal, support_only), "N3 malformed side shift changes node value")
print(f"  lam={lam_n3}, U(lam)={Uval}: U^2={R_n3.pow(Uval,2)} nonzero, U^3=0")
print(f"  common shift s=0: full two-side value={full_common} == support-only value={support_only}; "
      f"off-support residual=0")
print(f"  malformed side-B shift s'=-1 (still P+s'>=1 on domain): off-support residual="
      f"{residual_mal} nonzero; full value={full_mal} != support-only {support_only}")
print("  => support-only evaluation/valuation is valid only with the shared shift/common base")

# ===========================================================================
section("SECTION 4. C9-1 GR(27,5) fixtures: B3-1 and B3-2")
# ===========================================================================

# GR(27,5): p=3, a=3 (e=2), m=5, f~ = X^5 + 2 X^4 + 1 (f_lo=[1,0,0,0,2])
R5 = make_ring(3, 3, 5, [1, 0, 0, 0, 2])
check(R5.M == 27 and R5.m == 5, "GR(27,5) ring parameters")
x_el5 = (0, 1, 0, 0, 0)
U5_0 = [R5.one, R5.one, R5.smul(3, x_el5)]  # 1 + t + 3X t^2, deg <=2
# node values at -1 = (2,0,0,0,0)
lam_m1_5 = (2, 0, 0, 0, 0)
U5_m1 = eval_series(R5, U5_0, lam_m1_5)
# Note: the node is the canonical lift (2,0,0,0,0) of residue -1 mod 3,
# not the ring element -1=(26,0,0,0,0); U5_0 has t^2 coefficient 3X, so
# at this lift U5_m1 = 1 + 2 + 3X*4 = 3 + 12X (valuation 1, nonzero nonunit).
check(U5_m1 == R5.from_coords((3, 12, 0, 0, 0)), "B3 U(2,0,0,0,0)=3+12X")
check(vp(R5, U5_m1) == 1, "B3 U(2,0,0,0,0) valuation 1")
print(f"  canonical lift lam=(2,0,0,0,0) of residue -1 mod 3: U0(lam)={U5_m1} "
      f"(=3+12X, v_p=1; nonzero nonunit)")

# --- B3-1: 1875 domain terms, N'=40 ---
dom_B31 = []
for d10 in range(5):
    for d20 in range(5):
        for d11 in range(5):
            for d21 in range(5):
                for z in (-1, 0, 1):
                    P = d10 * d11 + z
                    E = z * z
                    dom_B31.append({"P": (P,), "E": E, "w": 9})
nodes_B31 = nodes_for(R5, 40)
stats_B31 = analyze_case(
    "B3-1 GR(27,5) fixture (C9-1)",
    R5, [U5_0], dom_B31, nodes_B31, verbose="interesting",
    note="P=d10*d11+z in [-1,17], s=2, k in [1,19], weights 9 (v_p=2); N'=40"
)
# swap max/min bounds fields printed above; confirm expected node counts from C9
check(stats_B31["N"] == 40 and stats_B31["D"] == 1875, "B3-1 N'=40, D=1875")
check(stats_B31["pred_counts"]["ind_weight"] == 1, "B3-1 full-term C9 bound predicts 1 zero node")
# base-only misses because min k=1 and v=1 -> 1 < 3; weight 9 supplies v=2
check(stats_B31["pred_counts"]["ind_base"] == 0, "B3-1 base-only C9 bound predicts 0 zero nodes")
check(stats_B31["actual_zero"] >= 1, "B3-1 at least lambda=-1 actual zero")

# --- B3-2: two bases, 60 outer points, 18 support, N'=43 ---
B = 5
K_B32 = 2
l_dom = [-1, 0, 1]
nu_dom = [-2, -1, 0, 1, 2]
k_dom = [-2, -1, 0, 1]
dom_B32 = []      # support entries with signed weight 9*diff
full_B32 = []     # all 60 domain points with P tuple for full-domain bounds
for lv in l_dom:
    for nu in nu_dom:
        for kv in k_dom:
            E = lv * (lv - 1) // 2 + (nu + 1) * nu // 2 + nu * kv
            indA = 1 if 8 * K_B32 * nu >= 1 * (2 * kv + 1) else 0
            indB = 1 if 8 * K_B32 * nu >= B ** 2 * (2 * kv + 1) else 0
            diff = indA - indB
            P1 = nu * kv + lv
            P2 = kv * kv - lv
            full_B32.append({"P": (P1, P2), "E": E, "w": 9 * diff})
            if diff != 0:
                dom_B32.append({"P": (P1, P2), "E": E, "w": 9 * diff})
U5_1b = [R5.one, R5.one, R5.smul(3, x_el5)]          # same as B3-1 U0
U5_2b = [R5.one, R5.add(R5.one, x_el5), R5.smul(3, R5.one)]  # 1+(1+X)t+3t^2
check(len(dom_B32) == 18 and len(full_B32) == 60, "B3-2 support 18, domain 60")
nodes_B32 = nodes_for(R5, 43)
l1_full = min(d["P"][0] for d in full_B32); u1_full = max(d["P"][0] for d in full_B32)
l2_full = min(d["P"][1] for d in full_B32); u2_full = max(d["P"][1] for d in full_B32)
s1_full = max(0, 1 - l1_full)
s2_full = max(0, 1 - l2_full)
check((l1_full, u1_full, s1_full) == (-5, 5, 6), "B3-2 full-domain P1 bounds")
check((l2_full, u2_full, s2_full) == (-1, 5, 2), "B3-2 full-domain P2 bounds")
stats_B32 = analyze_case(
    "B3-2 GR(27,5) fixture (C9-1 two bases)",
    R5, [U5_1b, U5_2b], dom_B32, nodes_B32, verbose="interesting",
    note="full domain P1 in [-5,5], s1=6; P2 in [-1,5], s2=2; support k1 in [5,11], k2 in [1,7]; weights 9; N'=43",
    bounds=([-5, -1], [5, 5])
)
check(stats_B32["N"] == 43 and stats_B32["D"] == 18, "B3-2 N'=43, support 18")
# Identify nonunit base residue roots mod 3 in F_{3^5}
# U1 mod3 = 1+t -> root lambda=-1; U2 mod3=1+(1+X)t -> root lambda=-1/(1+X)
one_plus_X = R5.add(R5.one, x_el5)
root2_mod_p = R5.neg(R5.inv(one_plus_X))  # in R, but this gives lift of root mod 3? inv is mod27; reduce mod3 canonical
root2_res = tuple(c % 3 for c in R5.neg(R5.inv(one_plus_X)))
# canonical node index (base-3 digits low->high + 1)
idx2 = 1 + sum(root2_res[i] * (3 ** i) for i in range(5))
print(f"  B3-2 U2 mod 3 root residue={root2_res}, canonical node index (1-based)={idx2}; "
      f"in N'=43 node set: {idx2 <= 43}")
# count nodes in N'=43 where U1 or U2 nonunit
nonunit_nodes_B32 = [rec["lam"] for rec in stats_B32["records"] if rec["nonunit_bases"]]
print(f"  B3-2 nonunit-base nodes among first 43: {nonunit_nodes_B32}")
print(f"  B3-2 full-domain bounds: P1 in [{l1_full},{u1_full}] s1={s1_full} min k1={l1_full+s1_full}; "
      f"P2 in [{l2_full},{u2_full}] s2={s2_full} min k2={l2_full+s2_full}")
print(f"  B3-2 support k ranges: k1 in [{stats_B32['min_k'][0]},{stats_B32['max_k'][0]}], "
      f"k2 in [{stats_B32['min_k'][1]},{stats_B32['max_k'][1]}]; weight v_p=2")
print(f"  At lam=(2,0,0,0,0) (U1 v=1, U2 unit): base-only C9-ind full bound "
      f"v1*(l1+s1)={1*(l1_full+s1_full)}<3 (misses); base-only exact support min "
      f"v1*support_min_k1={stats_B32['min_k'][0]}>=3 (proves zero); weight-incl C9-ind "
      f"2+1={2+1*(l1_full+s1_full)}>=3 (proves zero); weight-incl support min "
      f"2+{stats_B32['min_k'][0]}={2+stats_B32['min_k'][0]}>=3 (proves zero)")

# ===========================================================================
section("SECTION 5. C11-04 exact GR(27,3) fixture: full node enumeration and bounds")
# ===========================================================================

R3 = make_ring(3, 3, 3, [1, 0, 2])  # (Z/27)[X]/(X^3+2X^2+1)
check(R3.M == 27 and R3.m == 3, "GR(27,3) ring")
A_COEFF3 = R3.from_coords((1, 3, 0))  # a=1+3X
U3 = [R3.one, A_COEFF3]                # U(t)=1+a t mod t^2 (K=1)
nodes_C11_18 = nodes_for(R3, 18)
nodes_C11_all26 = all_nodes(R3)
LAMBDA_STAR3 = (0, 1, 0)
check(LAMBDA_STAR3 in nodes_C11_18, "lambda*=X in first 18 nodes")

# cone domain P=nu*k+l-1 in [-6,4], s_P=7, k=P+7; E as in oracle; chi=indA-indB
dom_C11_full = []
dom_C11_support = []
for lv in range(-1, 2):
    for nu in range(-2, 3):
        for kv in range(-2, 2):
            E = lv * (lv - 1) // 2 + (nu + 1) * nu // 2 + nu * kv
            P = nu * kv + lv - 1
            indA = 1 if nu >= 0 else 0
            indB = 1 if kv < 0 else 0
            chi = indA - indB
            w = 225 * chi
            entry = {"P": (P,), "E": E, "w": w}
            dom_C11_full.append(entry)
            if chi != 0:
                dom_C11_support.append(entry)
check(len(dom_C11_full) == 60 and len(dom_C11_support) == 30, "C11 domain 60/support 30")
P_min_full = min(d["P"][0] for d in dom_C11_full)
P_max_full = max(d["P"][0] for d in dom_C11_full)
S_P = max(0, 1 - P_min_full)
k_full_min = P_min_full + S_P
k_supp_min = min(d["P"][0] + S_P for d in dom_C11_support)
E_max_supp = max(d["E"] for d in dom_C11_support)
N_NEW_C11 = 1 + E_max_supp + 1 * (P_max_full + S_P)
check((P_min_full, P_max_full, S_P) == (-6, 4, 7), "C11 P bounds/s")
check((k_full_min, k_supp_min) == (1, 5), "C11 min k full=1, support=5")
check(N_NEW_C11 == 18, "C11 N'=18")

# Direct full value at lambda* as oracle check (should be (0,9,0))
def c11_node_value(lam):
    Uval = eval_series(R3, U3, lam)
    li = R3.inv(lam)
    li2 = R3.mul(li, li)
    acc = R3.zero
    for d in dom_C11_support:
        up = R3.pow(Uval, d["P"][0] + S_P)
        lp = R3.pow(lam, d["E"] + 2)  # s_E=2
        term = R3.mul(R3.mul(up, lp), li2)
        acc = R3.add(acc, R3.smul(d["w"], term))
    return acc

T_star = c11_node_value(LAMBDA_STAR3)
check(T_star == (0, 9, 0), "C11 lambda* value (0,9,0)")
print(f"  lambda*=X value={T_star} (reconciles C11-04 (0,9,0)); P in [{P_min_full},{P_max_full}] "
      f"s_P={S_P}; k full min={k_full_min}, support min={k_supp_min}; E*={E_max_supp}; N'={N_NEW_C11}")
stats_C11_18 = analyze_case(
    "C11-04 GR(27,3) first 18 interpolation nodes (support 30)",
    R3, [U3], dom_C11_support, nodes_C11_18, verbose="interesting",
    note="full-domain P in [-6,4], s_P=7; support k=P+7 in [5,11]; U=1+(1+3X)t, weights 225*chi (v_p=2); N'=18",
    bounds=([-6], [4])
)
stats_C11_all26 = analyze_case(
    "C11-04 GR(27,3) all 26 nonzero residues (support 30)",
    R3, [U3], dom_C11_support, nodes_C11_all26, verbose="none",
    note="same fixture over full residue field; full-domain bounds",
    bounds=([-6], [4])
)
# Also compare full-domain C9 bound at lambda=-1 explicitly
lam_m1_3 = (2, 0, 0)
U3_m1 = eval_series(R3, U3, lam_m1_3)
check(U3_m1 == (3, 6, 0), "C11 U(-1)=3+6X")
check(vp(R3, U3_m1) == 1 and R3.is_zero(R3.pow(U3_m1, 3)), "C11 U(-1) v=1, U^3=0")
v3_weight = vp_scalar(R3, 225)
check(v3_weight == 2, "v_3(225)=2")
lb_base_full = 1 * k_full_min
lb_base_supp = 1 * k_supp_min
lb_w_full = v3_weight + 1 * k_full_min
lb_w_supp = v3_weight + 1 * k_supp_min
print(f"  at lambda=-1: v_p(U)=1, min k full={k_full_min}, min k support={k_supp_min}, "
      f"v_p(225)={v3_weight}, threshold a=3")
print(f"    base-only C9-1 full-domain bound: {lb_base_full} < 3 (MISSES zero node)")
print(f"    base-only exact support min:      {lb_base_supp} >= 3 (proves zero)")
print(f"    weight-incl C9-1 full bound:      {lb_w_full} >= 3 (proves zero)")
print(f"    weight-incl exact support min:    {lb_w_supp} >= 3 (proves zero)")
check(lb_base_full < 3 and lb_base_supp >= 3 and lb_w_full >= 3 and lb_w_supp >= 3,
      "C11 bound comparison values")
# Nonunit inversion control at C11 lambda=-1
inv_ok = True
try:
    R3.inv(U3_m1)
    inv_ok = False
except ZeroDivisionError:
    pass
# series inverse U'(t)=1-a t; evaluate at -1
U3_prime = [R3.one, R3.neg(A_COEFF3)]
U3p_m1 = eval_series(R3, U3_prime, lam_m1_3)
prod_m1 = R3.mul(U3_m1, U3p_m1)
check(inv_ok and (not R3.is_unit(U3_m1)), "C11 nonunit lambda=-1 has no ring inverse")
check(prod_m1 != R3.one, "C11 U(-1) U'(-1) != 1 at scalar node")
print(f"  C11 nonunit node lambda=-1: U(-1)={U3_m1} nonunit; ring inv available=False; "
      f"U'(-1)={U3p_m1}; U(-1)U'(-1)={prod_m1} != 1")

# ===========================================================================
section("SECTION 6. Large-prime field e=0 stopping rule")
# ===========================================================================
# e=0 => M0=p^1; R=(Z/pZ)[X]/(f~) is a field (GR(p, m)). Every nonzero element
# is a unit; v_p(x) in {0} for nonzero, v_p(0)=a=1. No positive-valuation nonzero
# nonunit exists at all. Test with p=65537, m=1 (prime field) and p=101, m=2.
p_lp = 65537
R_lp = make_ring(p_lp, 1, 1, [0])  # Z/65537Z, a=1, e=0
check(R_lp.a == 1 and R_lp.e == 0 and R_lp.M == p_lp, "large-prime e=0 ring params")
lp_nodes = nodes_for(R_lp, 18)
# base series linear U(t)=1+c t with c chosen so U(nodes) nonzero (unit) at all 18 nodes
c_lp = R_lp.from_int(12345)
U_lp = linear_series(R_lp, c_lp, K=2)
vals_lp = [eval_series(R_lp, U_lp, lam) for lam in lp_nodes]
vps_lp = [vp(R_lp, x) for x in vals_lp]
unit_lp = [R_lp.is_unit(x) for x in vals_lp]
check(all(v == 0 for v in vps_lp) and all(unit_lp), "large-prime all basis values units")
# Check all nonzero field elements are units (sample all 65536 for p=65537)
all_units_lp = all(R_lp.is_unit((x,)) for x in range(1, p_lp))
check(all_units_lp, "every nonzero element of F_65537 is a unit")
# domain with positive exponents; predicted zero nodes = 0
dom_lp = [{"P": (0,), "E": 0, "w": 1}, {"P": (1,), "E": 0, "w": 1}]
stats_lp = analyze_case(
    "large-prime field F_65537, e=0, all node values units",
    R_lp, [U_lp], dom_lp, lp_nodes, verbose="none",
    note="no nonzero nonunit exists; 0/18 nodes certifiable -> stopping rule triggers"
)
check(stats_lp["nonunit_nodes"] == 0, "large-prime no nonunit base nodes")
check(stats_lp["actual_zero"] == 0, "large-prime no zero node values")
check(stats_lp["pred_counts"]["exact_weight"] == 0, "large-prime valuation predicts no zero")
stop_triggered = (stats_lp["nonunit_nodes"] == 0 and stats_lp["pred_counts"]["exact_weight"] == 0)
print(f"  F_{p_lp} (e=0, M0={p_lp}): all 65536 nonzero elements units={all_units_lp}; "
      f"18-node bases units=18/18; predicted zero nodes=0; actual zero nodes=0; "
      f"stop ordinary large-prime valuation optimization={stop_triggered}")
# Contrast: zero base in e=0 is the only way a term dies (zero element, not positive valuation)
lam_zero_node = lp_nodes[0]
U_lp_zero = base_with_value_at(R_lp, lam_zero_node, R_lp.zero, K=2)
x0_lp = eval_series(R_lp, U_lp_zero, lam_zero_node)
check(R_lp.is_zero(x0_lp) and vp(R_lp, x0_lp) == 1, "e=0 exact zero base has v=a=1")
print(f"  e=0 exact zero base at one node: U(lam)={x0_lp}, v_p={vp(R_lp,x0_lp)}=a; "
      f"this is an exact root/zero, not a nonzero nonunit p-adic obstruction (no v in 1..e)")

# ===========================================================================
section("SECTION 7. Cost accounting and saved node evaluations")
# ===========================================================================

def saved_summary(stats, variant="exact_weight"):
    N = stats["N"]
    pred = stats["pred_counts"][variant]
    actual = stats["actual_zero"]
    saved = pred  # soundness assertions guarantee every predicted node is actual zero
    return {
        "N": N, "pred": pred, "actual": actual, "saved": saved,
        "pct": (100.0 * saved / N) if N else 0.0,
        "false_pos": stats["false_pos"][variant],
    }

summary_rows = [
    ("T1 positive val/exponent too small", stats_T1, "exact_weight"),
    ("T2 lower exponent 0 partial subset", stats_T2, "exact_weight"),
    ("T3 whole node boundary kv=a", stats_T3, "ind_base"),
    ("T4a multi-base combined a=2", stats_T4a, "exact_base"),
    ("T4b multi-base combined a=3", stats_T4b, "exact_base"),
    ("T5 exact extrema vs individual", stats_T5, "exact_base"),
    ("T6 unit base nodes", stats_T6, "exact_weight"),
    ("T6b unit + cancellation", stats_T6b, "exact_weight"),
    ("B3-1 GR(27,5), N'=40", stats_B31, "ind_weight"),
    ("B3-2 GR(27,5), N'=43", stats_B32, "ind_weight"),
    ("C11-04 GR(27,3), first 18", stats_C11_18, "exact_weight"),
    ("C11-04 GR(27,3), all 26", stats_C11_all26, "exact_weight"),
    ("F_65537 e=0 large prime", stats_lp, "exact_weight"),
]

print("\n  Table: toy/fixture node counts (valid sound predictors; 0 false positives):")
print("  case                                  N   r   D   pred saved actual  missed  %saved  termZero/total  partialNodes  unitNodes")
for label, st, var in summary_rows:
    ss = saved_summary(st, var)
    missed = st["missed_actual"][var]
    print(f"  {label:36s} {st['N']:4d} {st['r']:2d} {st['D']:5d} "
          f"{ss['pred']:4d} {ss['saved']:5d} {ss['actual']:6d} {missed:7d} "
          f"{ss['pct']:7.2f}% {st['zero_term_slots']:7d}/{st['total_slots']:<7d} "
          f"{st['partial_nodes']:12d} {st['unit_nodes']:10d}")

# Base-only vs weight-inclusive for fixture rows explicitly
print("\n  Fixture base-only vs full-term (weight-inclusive) saved node evaluations:")
for label, st in (("B3-1 GR(27,5) N'=40", stats_B31),
                  ("B3-2 GR(27,5) N'=43", stats_B32),
                  ("C11-04 GR(27,3) N'=18", stats_C11_18),
                  ("C11-04 GR(27,3) all26", stats_C11_all26)):
    p_base = st["pred_counts"]["exact_base"]
    p_w = st["pred_counts"]["exact_weight"]
    p_ind_base = st["pred_counts"]["ind_base"]
    p_ind_w = st["pred_counts"]["ind_weight"]
    print(f"  {label:26s}: C9-ind base={p_ind_base}, C9-ind weight={p_ind_w}, "
          f"exact-domain base={p_base}, exact-domain weight={p_w}, actualZero={st['actual_zero']}")

# Cost overhead model (toy operation counts + paper scaling separation)
print("\n  Overhead accounting per analyzed case:")
print("  case                             N*r base-node valuations  coord checks (<=)  naive term-slots N*D  saved local node evals")
for label, st, var in summary_rows:
    ss = saved_summary(st, var)
    print(f"  {label:32s} {st['N']*st['r']:6d} {st['coord_checks']:18d} "
          f"{st['N']*st['D']:18d} {ss['saved']:18d}")
print("\n  Extra partitions for whole-node predictors: 0 (node marked zero and inserted as 0 at its node slot).")
print("  Partial term-subset vanishing would require extra indicator/partition constraints in Section 8;")
print("  such filtering is NOT charged as saved node calls and is counted only as exact algebra in the toy.")
print("  Structural bound: U_i(lam) mod p is a nonzero polynomial of degree <= deg_t U_i <= K_i (constant")
print("  coefficient unit), so at most sum_i deg_t(U_i) <= rK distinct residue classes (hence nodes) can")
print("  have any nonunit base; all other node bases are units. Base-induced whole-node zero proof can")
print("  therefore skip at most rK node slots per group, independently of p^m and N'.")

# Total saved across fixture/demo table (excluding duplicates? report per-case)
print(f"\n  Summary counts saved (full-term predictor) on C11/C9 fixtures: "
      f"C11-04 18-node set {saved_summary(stats_C11_18,'exact_weight')['saved']}/18; "
      f"B3-1 {saved_summary(stats_B31,'ind_weight')['saved']}/{stats_B31['N']}; "
      f"B3-2 {saved_summary(stats_B32,'ind_weight')['saved']}/{stats_B32['N']}.")
print("  Toy/small-characteristic savings are real node-call avoidances, but are O(rK) at most and")
print("  change only hidden constant factors (no leading L-constant change); no O(n^(1/3))/ECDLP claim.")

# ===========================================================================
section("SUMMARY")
# ===========================================================================
elapsed = time.perf_counter() - T0
print(f"Total check() assertions passed: {PASS}; failed: {FAIL}")
print(f"Elapsed seconds: {elapsed:.3f}")
if FAIL != 0:
    print("CHECKS FAILED")
    sys.exit(1)
print("ALL CHECKS PASSED")
