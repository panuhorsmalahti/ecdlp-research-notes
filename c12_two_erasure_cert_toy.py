#!/usr/bin/env python3
"""
c12_two_erasure_cert_toy.py

Deterministic, exact, pure-stdlib diagnostics for CODEX_NEXT_IDEAS_12.md
C12-23: certify all two-erasure cases without enumerating pairs for the binary
trace-interpolation evaluation image at the main-local row d=2, s=64.

Scope and claim discipline:
  * binary-field secondary track only;
  * no ordinary prime-field O(n^(1/3)), sub-rho, practical ECDLP, or
    generic-curve claim;
  * all fields and matrices are exact finite algebraic objects;
  * the finite certificate below is for one explicit theorem-valid planted
    table at d=2, s=64, not an exponent-uniqueness or decoder theorem.

Run from workspace:
    python c12_two_erasure_cert_toy.py > c12_two_erasure_cert_output.txt
"""

import time
from collections import Counter

T0 = time.time()
STATS = Counter()


def bump(key, val=1):
    STATS[key] += val


# ---------------------------------------------------------------------------
# Exact small fields GF(2^m), polynomial basis, exp/log tables
# ---------------------------------------------------------------------------

class SmallGF:
    def __init__(self, m, poly):
        self.m = m
        self.poly = poly
        self.q = 1 << m
        self.order = self.q - 1
        order = self.order
        q = self.q
        exp = [0] * (5 * order)
        log = [0] * q
        x = 1
        for i in range(order):
            exp[i] = x
            log[x] = i
            x <<= 1
            if x & q:
                x ^= poly
            if x == 1 and i != order - 1:
                raise ValueError("polynomial is not primitive")
        if x != 1:
            raise ValueError("primitive polynomial check failed")
        for i in range(order, 2 * order):
            exp[i] = exp[i - order]
        log[0] = 2 * order
        self.exp = exp
        self.log = log

    def mul(self, a, b):
        return self.exp[self.log[a] + self.log[b]]

    def inv(self, a):
        if a == 0:
            raise ZeroDivisionError
        return self.exp[self.order - self.log[a]]

    def pow(self, a, e):
        if e == 0:
            return 1
        if a == 0:
            return 0
        return self.exp[(self.log[a] * e) % self.order]


def rank_small(rows, ncols, gf):
    """Exact rank over a small field."""
    if not rows or ncols == 0:
        return 0
    A = [row[:] for row in rows]
    m = len(A)
    rank = 0
    for col in range(ncols):
        p = -1
        for r in range(rank, m):
            if A[r][col]:
                p = r
                break
        if p < 0:
            continue
        A[rank], A[p] = A[p], A[rank]
        iv = gf.inv(A[rank][col])
        for j in range(col, ncols):
            A[rank][j] = gf.mul(A[rank][j], iv)
        for r in range(rank + 1, m):
            f = A[r][col]
            if f:
                for j in range(col, ncols):
                    A[r][j] ^= gf.mul(f, A[rank][j])
        rank += 1
        if rank == m:
            break
    return rank


def nullspace_small(rows, ncols, gf):
    """RREF nullspace basis of rows (length ncols) over a small field."""
    A = [row[:] for row in rows]
    m = len(A)
    pivots = []
    rank = 0
    for col in range(ncols):
        p = -1
        for r in range(rank, m):
            if A[r][col]:
                p = r
                break
        if p < 0:
            continue
        A[rank], A[p] = A[p], A[rank]
        iv = gf.inv(A[rank][col])
        for j in range(col, ncols):
            A[rank][j] = gf.mul(A[rank][j], iv)
        for r in range(m):
            if r != rank and A[r][col]:
                f = A[r][col]
                for j in range(col, ncols):
                    A[r][j] ^= gf.mul(f, A[rank][j])
        pivots.append(col)
        rank += 1
        if rank == m:
            break
    pset = set(pivots)
    free = [c for c in range(ncols) if c not in pset]
    basis = []
    for fc in free:
        v = [0] * ncols
        v[fc] = 1
        for ri, pc in enumerate(pivots):
            v[pc] = A[ri][fc]
        basis.append(v)
    return basis, rank


def small_certificate(cols, gf):
    """Zero/projective classes of a list of columns over a small field."""
    zero = []
    collisions = []
    canon = []
    rep = {}
    for idx, col in enumerate(cols):
        first = -1
        for j, v in enumerate(col):
            if v:
                first = j
                break
        if first < 0:
            zero.append(idx)
            canon.append(None)
            continue
        iv = gf.inv(col[first])
        tup = tuple(gf.mul(v, iv) for v in col)
        canon.append(tup)
        if tup in rep:
            collisions.append((rep[tup], idx))
        else:
            rep[tup] = idx
    return zero, collisions, canon


def small_pair_rank(cols, i, j, gf):
    h = len(cols[i])
    rows = [[cols[i][r], cols[j][r]] for r in range(h)]
    return rank_small(rows, 2, gf)


# ---------------------------------------------------------------------------
# Section 1: exact small-field validation of the two-column criterion
# ---------------------------------------------------------------------------

def section_small_fields():
    print("=" * 78)
    print("SECTION 1. SMALL-FIELD DIRECT RANK TESTS VS NORMALIZED-COLUMN CRITERION")
    print("=" * 78)
    print("Exact criterion (PROVEN): for any parity-check matrix H of a code C,")
    print("  E = {i,j} is safe (rank M_{Omega\\E} = rank M_Omega, no new kernel)")
    print("  iff rank(H_E) = 2, iff h_i,h_j are both nonzero and not scalar")
    print("  multiples (projectively distinct).  Normalize a nonzero column by")
    print("  the inverse of its first nonzero coordinate; compare exact tuples.")
    print()

    fields = [
        ("F_2^4", 4, 0x13),
        ("F_2^6", 6, 0x43),
        ("F_2^8", 8, 0x11D),
    ]
    total_pairs = 0
    total_rank_calls = 0
    all_ok = True

    for label, m, poly in fields:
        gf = SmallGF(m, poly)
        h = 3
        n = 6
        # Clean H: columns with different support patterns; projectively distinct.
        clean_cols = [
            [1, 0, 0], [0, 1, 0], [0, 0, 1],
            [1, 1, 0], [1, 0, 1], [0, 1, 1],
        ]
        zero, cols_col, canon = small_certificate(clean_cols, gf)
        ps = []
        for i in range(n):
            for j in range(i + 1, n):
                r = small_pair_rank(clean_cols, i, j, gf)
                total_rank_calls += 1
                total_pairs += 1
                ps.append(r)
        assert not zero and not cols_col and all(r == 2 for r in ps)

        # Exact duplicate column control.
        dup_cols = [c[:] for c in clean_cols]
        dup_cols[1] = dup_cols[0][:]
        z_dup, c_dup, _ = small_certificate(dup_cols, gf)
        r_dup = small_pair_rank(dup_cols, 0, 1, gf)
        total_rank_calls += 1
        assert not z_dup and (0, 1) in c_dup and r_dup == 1

        # Nonzero scalar-multiple control (distinct array, same projective class).
        alpha = gf.exp[1]
        assert alpha not in (0, 1)
        sc_cols = [c[:] for c in clean_cols]
        sc_cols[1] = [gf.mul(alpha, v) for v in sc_cols[0]]
        assert sc_cols[1] != sc_cols[0]
        z_sc, c_sc, _ = small_certificate(sc_cols, gf)
        r_sc = small_pair_rank(sc_cols, 0, 1, gf)
        total_rank_calls += 1
        assert not z_sc and (0, 1) in c_sc and r_sc == 1

        # Zero column control.
        zc_cols = [c[:] for c in clean_cols]
        zc_cols[1] = [0, 0, 0]
        z_zc, c_zc, canon_zc = small_certificate(zc_cols, gf)
        r_zc = small_pair_rank(zc_cols, 0, 1, gf)
        total_rank_calls += 1
        assert z_zc == [1] and not c_zc and r_zc == 1

        # Combined bad H: projective class {0,1,2}, zero column 3, others clean.
        bad_cols = [
            [1, 0, 0],
            [1, 0, 0],
            [gf.mul(alpha, 1), 0, 0],
            [0, 0, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 1, 0],
        ]
        nb = len(bad_cols)
        z_bad, c_bad, canon_bad = small_certificate(bad_cols, gf)
        unsafe_direct = []
        for i in range(nb):
            for j in range(i + 1, nb):
                r = small_pair_rank(bad_cols, i, j, gf)
                total_rank_calls += 1
                total_pairs += 1
                if r < 2:
                    unsafe_direct.append((i, j))
        unsafe_crit = []
        for i in range(nb):
            for j in range(i + 1, nb):
                if (canon_bad[i] is None or canon_bad[j] is None
                        or canon_bad[i] == canon_bad[j]):
                    unsafe_crit.append((i, j))
        agree = unsafe_direct == unsafe_crit
        assert agree and len(unsafe_direct) == 9

        print(f"{label}: q={gf.q}; rank calls so far={total_rank_calls}")
        print(f"  clean 3x6 H: zero={zero}, collisions={cols_col}, "
              f"direct pair ranks all 2: {all(r == 2 for r in ps)}")
        print(f"  exact duplicate col pair (0,1): direct rank={r_dup}, "
              f"normalized collision={(0, 1) in c_dup}")
        print(f"  scalar multiple alpha=exp[1]={alpha}: direct rank={r_sc}, "
              f"normalized collision={(0, 1) in c_sc}")
        print(f"  zero column col1: direct rank(0,1)={r_zc}, zero flagged={z_zc}")
        print(f"  combined 3x7 bad H: direct unsafe pairs={len(unsafe_direct)}/"
              f"{nb*(nb-1)//2}, criterion unsafe={len(unsafe_crit)}, "
              f"exact set agreement={agree}")
        print(f"    zero list={z_bad}, collision list={c_bad}")
        all_ok = all_ok and agree

    # Rank identity on small evaluation-code parity checks, all singles/pairs.
    print()
    print("Rank identity r - rank M_{Omega\\E} = |E| - rank(H_E) on small M:")
    rank_identity_checks = 0
    for label, m, poly, n, C in [
        ("F_2^4", 4, 0x13, 4, 3),
        ("F_2^6", 6, 0x43, 7, 3),
        ("F_2^8", 8, 0x11D, 8, 4),
    ]:
        gf = SmallGF(m, poly)
        zs = [gf.pow(gf.exp[1], e) for e in range(n)]
        M = [[gf.pow(z, j) for j in range(C)] for z in zs]
        rM = rank_small(M, C, gf)
        MT = [[M[i][j] for i in range(n)] for j in range(C)]
        Hbasis, hr = nullspace_small(MT, n, gf)
        assert hr == rM and len(Hbasis) == n - rM
        Hcols = [[Hbasis[r][i] for r in range(len(Hbasis))] for i in range(n)]
        zero, collisions, canon = small_certificate(Hcols, gf)
        dest_ranking = 0
        dest_criterion = 0
        ok = True
        for i in range(n):
            for j in range(i + 1, n):
                S = [s for s in range(n) if s not in (i, j)]
                MS = [M[s] for s in S]
                rS = rank_small(MS, C, gf)
                H_E_rows = [[Hcols[k][r] for k in (i, j)]
                            for r in range(len(Hbasis))]
                rHE = rank_small(H_E_rows, 2, gf)
                lhs = rM - rS
                rhs = 2 - rHE
                rank_identity_checks += 1
                if lhs != rhs:
                    ok = False
                if lhs > 0:
                    dest_ranking += 1
                if rHE < 2:
                    dest_criterion += 1
        assert ok and dest_ranking == dest_criterion
        print(f"  {label}: M is {n}x{C}, rank={rM}, h=n-r={n-rM}; "
              f"all C({n},2)={n*(n-1)//2} pairs checked; rank identity={ok}; "
              f"destructive/rank-drop pairs={dest_ranking}; "
              f"H-criterion destructive pairs={dest_criterion}; "
              f"zero cols={len(zero)}, rep-collisions={len(collisions)}")
    print(f"  Total small-field rank identity checks: {rank_identity_checks}, "
          f"all exact: {all_ok}")
    print()
    return all_ok


# ---------------------------------------------------------------------------
# Section 2: GF(2^12) base field and GF(2^24) = GF(2^12)[t]/(t^2+t+delta)
# ---------------------------------------------------------------------------

class GF2_12:
    def __init__(self):
        self.m = 12
        self.poly = 0x1053  # x^12 + x^6 + x^4 + x + 1, primitive
        self.q = 4096
        self.order = 4095
        order = self.order
        q = self.q
        exp = [0] * (5 * order)
        log = [0] * q
        x = 1
        for i in range(order):
            exp[i] = x
            log[x] = i
            x <<= 1
            if x & q:
                x ^= self.poly
            if x == 1 and i != order - 1:
                raise ValueError("0x1053 is not primitive")
        if x != 1:
            raise ValueError("primitive check failed")
        for i in range(order, 2 * order):
            exp[i] = exp[i - order]
        log[0] = 2 * order  # sentinel: exp[la + log[0]] = 0 for all la
        self.exp = exp
        self.log = log
        tr = [0] * q
        for a in range(1, q):
            l = log[a]
            acc = 0
            for i in range(12):
                acc ^= exp[(l * (1 << i)) % order]
            tr[a] = acc
        self.tr = tr
        self.delta = next(a for a in range(1, q) if tr[a] == 1)
        self.dm = [exp[log[self.delta] + log[u]] for u in range(q)]

    def mul(self, a, b):
        return self.exp[self.log[a] + self.log[b]]

    def inv(self, a):
        if a == 0:
            raise ZeroDivisionError
        return self.exp[self.order - self.log[a]]

    def pow(self, a, e):
        if e == 0:
            return 1
        if a == 0:
            return 0
        return self.exp[(self.log[a] * e) % self.order]


def make_j_tower():
    K = GF2_12()

    def jin(a):
        a0, a1 = a
        if a0 == 0 and a1 == 0:
            raise ZeroDivisionError
        # Norm_{J/k}(a0 + a1 t) = a0^2 + a0 a1 + delta a1^2.
        n = K.mul(a0, a0) ^ K.mul(a0, a1) ^ K.mul(K.dm[a1], a1)
        ni = K.inv(n)
        return (K.mul(a0 ^ a1, ni), K.mul(a1, ni))

    def jmul(a, b):
        a0, a1 = a
        b0, b1 = b
        return (K.mul(a0, b0) ^ K.mul(K.dm[a1], b1),
                K.mul(a1, b0) ^ K.mul(a0 ^ a1, b1))

    def jpow(a, e):
        res = (1, 0)
        base = a
        while e:
            if e & 1:
                res = jmul(res, base)
            base = jmul(base, base)
            e >>= 1
        return res

    return K, jin, jmul, jpow


def rank_j_small(rows, ncols, jin, jmul):
    """Exact small rank over J."""
    A = [row[:] for row in rows]
    m = len(A)
    rank = 0
    for col in range(ncols):
        p = -1
        for r in range(rank, m):
            if A[r][col] != (0, 0):
                p = r
                break
        if p < 0:
            continue
        A[rank], A[p] = A[p], A[rank]
        iv = jin(A[rank][col])
        for j in range(col, ncols):
            A[rank][j] = jmul(A[rank][j], iv)
        for r in range(rank + 1, m):
            if A[r][col] != (0, 0):
                f = A[r][col]
                for j in range(col, ncols):
                    a = jmul(f, A[rank][j])
                    A[r][j] = (A[r][j][0] ^ a[0], A[r][j][1] ^ a[1])
        rank += 1
        if rank == m:
            break
    return rank


def j_certificate(cols, jin, jmul):
    """Zero/projective classes of columns over J (pairs of k elements)."""
    zero = []
    collisions = []
    rep = {}
    for idx, col in enumerate(cols):
        first = -1
        for j, v in enumerate(col):
            if v != (0, 0):
                first = j
                break
        if first < 0:
            zero.append(idx)
            continue
        iv = jin(col[first])
        tup = []
        for v in col:
            w = jmul(v, iv)
            tup.append(w[0] | (w[1] << 12))
        tup = tuple(tup)
        if tup in rep:
            collisions.append((rep[tup], idx))
        else:
            rep[tup] = idx
    return zero, collisions


# ---------------------------------------------------------------------------
# Section 2 body: theorem margins, actual d=2,s=64 construction and streaming
# ---------------------------------------------------------------------------

def section_margins_and_actual():
    K, jin, jmul, jpow = make_j_tower()
    exp = K.exp
    log = K.log
    dm = K.dm
    QK = K.q
    ORD = K.order
    assert K.delta == 2048

    d = 2
    s = 64
    ds = d * s
    C = 2 * ds + 1             # normalized homogeneous columns A_0..A_ds,D_1..D_ds
    C_hom = 2 * ds + 2         # with D_0 as well
    q = s * s
    N = q ** d - 1
    n_plant = 1                # paper global d=2n => n=1 here

    # beta = t in J = k[t]/(t^2+t+delta): q-Frobenius fixes k and sends t->t+1.
    beta = (0, 1)
    beta_q = jpow(beta, QK)
    beta_q2 = jpow(beta_q, QK)
    beta_inv = jin(beta)
    beta_i = [beta, beta_q]
    root_D = [jpow(beta_i[0], s), jpow(beta_i[1], s)]
    root_A = [jin(beta_i[0]), jin(beta_i[1])]
    roots_distinct_D = root_D[0] != root_D[1]
    roots_distinct_A = root_A[0] != root_A[1]
    roots_not_in_k = all(z[1] != 0 for z in root_D + root_A)

    # Omega_c for c=1, eta=0: z in k^*, Tr_{k/F2}(z + 1/z) = 1.
    Omega = []
    for z in range(1, QK):
        w = z ^ K.inv(z)
        if K.tr[w] == 1:
            Omega.append(z)
    n = len(Omega)
    assert n == 2024

    # Planted table R(z) = lambda (1 + beta z)^x.
    X = 0x123456
    lam = (1, 0)
    assert 0 <= X < N and lam == (1, 0)
    x0 = X % q
    x1 = X // q
    digits = [(x0 // s, x0 % s), (x1 // s, x1 % s)]
    # Check the table is genuinely J-valued (not all entries in k).
    non_k_R = 0
    for z in Omega:
        R = jpow((1, z), X)
        if R[1] != 0:
            non_k_R += 1

    # Hasse count for the quadratic twist: 2|Omega|+2 points; 2*sqrt(q)=2s.
    twist_points = 2 * n + 2
    hasse_slack = abs(twist_points - (q + 1))
    hasse_ok = hasse_slack <= 2 * s
    # Concrete curve-count arithmetic for d=2 (ancillary; global n>=4 still fails).
    m_curve = 4 * d * (q // (4 * d) + 1)
    curve_q_ok = (q < m_curve <= q + 4 * d)
    curve_trace_ok = (q + 1 - m_curve) ** 2 < q
    curve_4_ok = (m_curve % 4 == 0)

    l = 2 * d + 2
    e0 = 4 * d + 4
    e_max = s // 8 - 2 * d - 2
    e_crit = s // 8 - 2 * d - 1

    def sep(e):
        return q // 8 - (2 * ds + s * e)

    checks = [
        ("d >= 2", d >= 2, f"d={d}"),
        ("s power of two", s & (s - 1) == 0, f"s={s}=2^6"),
        ("s >= 32d (main thm:two)", s >= 32 * d, f"s={s}, 32d={32*d}"),
        ("q = s^2", q == s * s, f"q={q}"),
        ("N = q^d - 1", N == q ** d - 1, f"N={N}=2^24-1"),
        ("beta degree d=2 over k", beta_q != beta and beta_q2 == beta
         and beta_q[1] != 0, f"beta=t, beta^q={beta_q}, beta^(q^2)={beta_q2}"),
        ("beta_i, roots distinct / not in k",
         beta_i[0] != beta_i[1] and roots_distinct_D and roots_distinct_A
         and roots_not_in_k, f"root_D={root_D}, root_A={root_A}"),
        ("c=1 in k^x, eta=0 in F_2", True, "c=1, eta=0"),
        ("|Omega| > 2ds", n > 2 * ds, f"|Omega|={n} > {2*ds}"),
        ("|Omega| > ds (second-round uniqueness)", n > ds, f"{n} > {ds}"),
        ("Hasse bound for 2|Omega|+2", hasse_ok,
         f"{twist_points} vs q+1={q+1}, slack={hasse_slack} <= {2*s}"),
        ("l=2d+2 <= s/8", l <= s // 8, f"l={l} <= {s//8}"),
        ("2l < s", 2 * l < s, f"2l={2*l} < {s}"),
        ("q/8 - 2ds >= q/16 > s", q // 8 - 2 * ds >= q // 16 > s,
         f"{q//8-2*ds} >= {q//16} > {s}"),
        ("erasure threshold e_max=2, e_crit=3",
         e_max == 2 and e_crit == 3, f"e_max={e_max}, e_crit={e_crit}"),
        ("sep(e_max) > s, sep(e_crit) = s",
         sep(e_max) > s and sep(e_crit) == s,
         f"sep(0..3)={sep(0)},{sep(1)},{sep(2)},{sep(3)}; s={s}"),
        ("e_max < s/2", e_max < s // 2, f"{e_max} < {s//2}"),
        ("h_max(e_max) <= 2d (l unchanged)",
         (2 * ds + e_max + s // 2) // s <= 2 * d,
         f"floor((2ds+e+s/2)/s)={(2*ds+e_max+s//2)//s} <= {2*d}"),
        ("e0=4d+4 centered digit intervals inside [0,s)",
         e0 == 12 and 0 <= s // 2 - e0 <= s // 2 + 1 < s
         and 0 <= s // 2 <= s // 2 + e0 + 1 < s,
         f"a' in [{s//2-e0},{s//2+1}], b' in [{s//2},{s//2+e0+1}]"),
        ("shifted divisibility margins > e0",
         s - (s // 2 + 1) > e0 and (s // 2 + 1) > e0,
         f"s-(s/2+1)={s-(s//2+1)} > {e0}; s/2+1={s//2+1} > {e0}"),
        ("|Omega|-e_max > ds", n - e_max > ds, f"{n-e_max} > {ds}"),
        ("curve-count local inequalities (ancillary)",
         curve_q_ok and curve_trace_ok and curve_4_ok,
         f"m={m_curve}, 4|m, (q+1-m)^2={ (q+1-m_curve)**2 } < q"),
    ]

    print("=" * 78)
    print("SECTION 2. THEOREM MARGINS AND ACTUAL d=2, s=64 CONFIGURATION")
    print("=" * 78)
    print("Field: k = F_{2^12} (0x1053), J = F_{2^24} = k[t]/(t^2+t+delta), "
          f"delta={K.delta} (Tr=1).")
    print(f"Parameters: d={d}, s={s}, q={q}, ds={ds}, N={N}, C_hom={C_hom}, "
          f"C_norm={C}.")
    print(f"Planting: x=0x{X:X}={X}, lambda=1={lam}, base-s digits (a_i,b_i)={digits}.")
    print(f"Omega: |Omega|={n} (c=1, eta=0); R(z) not in k for "
          f"{non_k_R}/{n} samples z in Omega.")
    assert non_k_R == n
    print(f"beta=t; beta^q={beta_q}; beta^(q^2)={beta_q2}; beta^-1={beta_inv}; "
          f"root_D={root_D}; root_A={root_A}.")
    print("Theorem-margin checks (local thm:two / lem:interpolate / erasure proof):")
    all_margins = True
    for name, ok, detail in checks:
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {detail}")
        all_margins = all_margins and ok
    print(f"  [NOTE] global parameters.tex requires n>=4 with d=2n; here d=2 "
          f"gives n={n_plant}<4.")
    print("         Thus this is the smallest main-local interpolation row, not a")
    print("         global paper parameter row; all local hypothesis checks pass.")
    assert all_margins

    # ------------------------------------------------------------------
    # Build M_Omega (n x C) over J, using tower pairs.
    # Columns: A_0..A_ds (R(z) z^j, j=0..128), D_1..D_ds (z^{sj}, j=1..128).
    # ------------------------------------------------------------------
    def build_row(z):
        R = jpow((1, z), X)
        R0, R1 = R
        row0 = [0] * C
        row1 = [0] * C
        zj = 1
        for j in range(ds + 1):
            row0[j] = K.mul(R0, zj)
            row1[j] = K.mul(R1, zj)
            zj = K.mul(zj, z)
        w = K.pow(z, s)
        wj = w
        for j in range(1, ds + 1):
            row0[ds + j] = wj
            wj = K.mul(wj, w)
        return row0, row1

    t_m0 = time.time()
    allrows = [build_row(z) for z in Omega]
    t_build = time.time() - t_m0
    STATS["M_entries"] = n * C
    STATS["matrix_build_calls"] = n
    print()
    print(f"Built M_Omega: {n} x {C} = {n*C} J-entries in {t_build:.3f}s "
          f"(stored as two k-arrays per row).")
    # Spot-check row construction.
    ztest = Omega[5]
    rr0, rr1 = build_row(ztest)
    Rtest = jpow((1, ztest), X)
    assert (rr0[0], rr1[0]) == Rtest
    assert (rr0[ds], rr1[ds]) == (K.mul(Rtest[0], K.pow(ztest, ds)),
                                  K.mul(Rtest[1], K.pow(ztest, ds)))
    assert (rr0[C - 1], rr1[C - 1]) == (K.pow(ztest, s * ds), 0)
    bump("verification_checks", 3)

    # ------------------------------------------------------------------
    # Row-echelon basis: exact rank r, independent original row set P,
    # pivot columns Q.  This also supplies the baseline kernel deficit C-r.
    # ------------------------------------------------------------------
    def row_echelon_basis(rowlist):
        rows0 = []
        rows1 = []
        orig = []
        for idx, (a, b) in enumerate(rowlist):
            rows0.append(a[:])
            rows1.append(b[:])
            orig.append(idx)
        Nrows = len(rows0)
        rowpos = 0
        Q = []
        P = []
        scalar_updates = 0
        vec_updates = 0
        for col in range(C):
            if rowpos >= Nrows:
                break
            p = -1
            for rr in range(rowpos, Nrows):
                if rows0[rr][col] or rows1[rr][col]:
                    p = rr
                    break
            if p < 0:
                continue
            if p != rowpos:
                rows0[rowpos], rows0[p] = rows0[p], rows0[rowpos]
                rows1[rowpos], rows1[p] = rows1[p], rows1[rowpos]
                orig[rowpos], orig[p] = orig[p], orig[rowpos]
            inv = jin((rows0[rowpos][col], rows1[rowpos][col]))
            i0, i1 = inv
            li0, li1 = log[i0], log[i1]
            li1d = log[dm[i1]]
            li01 = log[i0 ^ i1]
            a0r = rows0[rowpos]
            a1r = rows1[rowpos]
            l0 = [log[v] for v in a0r[col:]]
            l1 = [log[v] for v in a1r[col:]]
            a0r[col:] = [exp[li0 + x] ^ exp[li1d + y] for x, y in zip(l0, l1)]
            a1r[col:] = [exp[li1 + x] ^ exp[li01 + y] for x, y in zip(l0, l1)]
            lp0 = [log[v] for v in a0r]
            lp1 = [log[v] for v in a1r]
            L = C - col - 1
            for rr in range(rowpos + 1, Nrows):
                b0 = rows0[rr][col]
                b1 = rows1[rr][col]
                if b0 == 0 and b1 == 0:
                    continue
                lb0, lb1 = log[b0], log[b1]
                lb1d = log[dm[b1]]
                lb01 = log[b0 ^ b1]
                x0 = rows0[rr]
                x1 = rows1[rr]
                x0[col] = 0
                x1[col] = 0
                if L > 0:
                    x0[col + 1:] = [x ^ exp[lb0 + a] ^ exp[lb1d + b]
                                    for x, a, b in zip(x0[col + 1:],
                                                       lp0[col + 1:],
                                                       lp1[col + 1:])]
                    x1[col + 1:] = [x ^ exp[lb1 + a] ^ exp[lb01 + b]
                                    for x, a, b in zip(x1[col + 1:],
                                                       lp0[col + 1:],
                                                       lp1[col + 1:])]
                    scalar_updates += L
                    vec_updates += 1
            P.append(orig[rowpos])
            Q.append(col)
            rowpos += 1
        return P, Q, rowpos, scalar_updates, vec_updates

    t_r0 = time.time()
    P_idx, Q_cols, r, elim_scalar, elim_vec = row_echelon_basis(allrows)
    t_rank = time.time() - t_r0
    assert len(set(P_idx)) == r and len(Q_cols) == r
    h = n - r
    kappa = C - r
    Pset = set(P_idx)
    F_idx = [i for i in range(n) if i not in Pset]
    assert len(F_idx) == h
    missing_cols = [c for c in range(C) if c not in set(Q_cols)]
    STATS["rank_elim_scalar_updates"] = elim_scalar
    STATS["rank_elim_vec_updates"] = elim_vec
    STATS["rank_rows_scanned"] = n
    print(f"Row-echelon basis: rank r={r}/{C}, baseline kappa=C-r={kappa}, "
          f"h=n-r={h}, pivot columns Q missing={missing_cols}, "
          f"time={t_rank:.3f}s.")
    print(f"  P independent original row indices: count={len(P_idx)}; "
          f"first5={P_idx[:5]}, last5={P_idx[-5:]}")
    print(f"  elimination charge: vector row updates={elim_vec}, "
          f"J-scalar multiply-adds={elim_scalar} "
          f"(4 k-mults each => {4*elim_scalar} k-mults).")

    # ------------------------------------------------------------------
    # Invert B = M_P[:,Q] (r x r) by exact Gauss-Jordan over J.
    # ------------------------------------------------------------------
    B0 = []
    B1 = []
    for idx in P_idx:
        a, b = allrows[idx]
        B0.append([a[j] for j in Q_cols])
        B1.append([b[j] for j in Q_cols])
    B0_orig = [row[:] for row in B0]
    B1_orig = [row[:] for row in B1]

    def invert_j(B0, B1, r):
        I0 = [[0] * r for _ in range(r)]
        I1 = [[0] * r for _ in range(r)]
        for i in range(r):
            I0[i][i] = 1
        scalar_updates = 0
        vec_updates = 0
        for k in range(r):
            p = -1
            for rr in range(k, r):
                if B0[rr][k] or B1[rr][k]:
                    p = rr
                    break
            if p < 0:
                raise ValueError(f"singular B at column {k}")
            if p != k:
                B0[k], B0[p] = B0[p], B0[k]
                B1[k], B1[p] = B1[p], B1[k]
                I0[k], I0[p] = I0[p], I0[k]
                I1[k], I1[p] = I1[p], I1[k]
            inv = jin((B0[k][k], B1[k][k]))
            i0, i1 = inv
            li0, li1 = log[i0], log[i1]
            li1d = log[dm[i1]]
            li01 = log[i0 ^ i1]
            for arr0, arr1, start in ((B0[k], B1[k], k),
                                      (I0[k], I1[k], 0)):
                l0 = [log[v] for v in arr0[start:]]
                l1 = [log[v] for v in arr1[start:]]
                arr0[start:] = [exp[li0 + x] ^ exp[li1d + y]
                                for x, y in zip(l0, l1)]
                arr1[start:] = [exp[li1 + x] ^ exp[li01 + y]
                                for x, y in zip(l0, l1)]
                scalar_updates += len(arr0) - start
            lb0 = [log[v] for v in B0[k]]
            lb1 = [log[v] for v in B1[k]]
            lr0 = [log[v] for v in I0[k]]
            lr1 = [log[v] for v in I1[k]]
            Lleft = r - k
            for i in range(r):
                if i == k:
                    continue
                a0 = B0[i][k]
                a1 = B1[i][k]
                if a0 == 0 and a1 == 0:
                    continue
                la0, la1 = log[a0], log[a1]
                la1d = log[dm[a1]]
                la01 = log[a0 ^ a1]
                x0, x1 = B0[i], B1[i]
                x0[k:] = [x ^ exp[la0 + a] ^ exp[la1d + b]
                          for x, a, b in zip(x0[k:], lb0[k:], lb1[k:])]
                x1[k:] = [x ^ exp[la1 + a] ^ exp[la01 + b]
                          for x, a, b in zip(x1[k:], lb0[k:], lb1[k:])]
                y0, y1 = I0[i], I1[i]
                y0[:] = [x ^ exp[la0 + a] ^ exp[la1d + b]
                         for x, a, b in zip(y0, lr0, lr1)]
                y1[:] = [x ^ exp[la1 + a] ^ exp[la01 + b]
                         for x, a, b in zip(y1, lr0, lr1)]
                scalar_updates += Lleft + r
                vec_updates += 1
        return I0, I1, scalar_updates, vec_updates

    t_i0 = time.time()
    I0, I1, inv_scalar, inv_vec = invert_j(B0, B1, r)
    t_inv = time.time() - t_i0
    STATS["inverse_scalar_updates"] = inv_scalar
    STATS["inverse_vec_updates"] = inv_vec
    print(f"Inverted B=M_P[:,Q] ({r}x{r}): time={t_inv:.3f}s; "
          f"vector updates={inv_vec}, J-scalar multiply-adds={inv_scalar} "
          f"(bound ~1.5 r^3={int(1.5*r**3)}).")

    # Exact full check I*B = I_r (r x r), plus recovering the baseline kernel.
    logI0 = [[log[v] for v in row] for row in I0]
    logI1 = [[log[v] for v in row] for row in I1]
    logB0 = [[log[v] for v in row] for row in B0_orig]
    logB1 = [[log[v] for v in row] for row in B1_orig]
    t_chk0 = time.time()
    check_scalar = 0
    for i in range(r):
        c0 = [0] * r
        c1 = [0] * r
        a0row, a1row = I0[i], I1[i]
        for k in range(r):
            a0 = a0row[k]
            a1 = a1row[k]
            if a0 == 0 and a1 == 0:
                continue
            la0, la1 = log[a0], log[a1]
            la1d = log[dm[a1]]
            la01 = log[a0 ^ a1]
            lb0, lb1 = logB0[k], logB1[k]
            c0 = [x ^ exp[la0 + a] ^ exp[la1d + b]
                  for x, a, b in zip(c0, lb0, lb1)]
            c1 = [x ^ exp[la1 + a] ^ exp[la01 + b]
                  for x, a, b in zip(c1, lb0, lb1)]
            check_scalar += r
        for j in range(r):
            want = 1 if i == j else 0
            if c0[j] != want or c1[j] != 0:
                raise AssertionError("I*B check failed")
    t_chk = time.time() - t_chk0
    STATS["inverse_verify_scalar_updates"] = check_scalar
    bump("verification_checks", r * r)
    print(f"  exact I*B=I_r check passed for all {r*r} entries "
          f"(time={t_chk:.3f}s, J-scalar multiply-adds={check_scalar}).")

    # Baseline kernel vector: if column j0 is nonpivot, v_j0=1 and v_Q = B^{-1} M_P[:,j0].
    if len(missing_cols) == 1:
        j0 = missing_cols[0]
        y0 = [allrows[idx][0][j0] for idx in P_idx]
        y1 = [allrows[idx][1][j0] for idx in P_idx]
        vQ0 = [0] * r
        vQ1 = [0] * r
        for i in range(r):
            acc0 = acc1 = 0
            for pidx in range(r):
                # (I[i][pidx]) * y[pidx]
                pro = jmul((I0[i][pidx], I1[i][pidx]), (y0[pidx], y1[pidx]))
                acc0 ^= pro[0]
                acc1 ^= pro[1]
            vQ0[i] = acc0
            vQ1[i] = acc1
        v0 = [0] * C
        v1 = [0] * C
        for qi, col in enumerate(Q_cols):
            v0[col] = vQ0[qi]
            v1[col] = vQ1[qi]
        v0[j0] = 1
        # Verify M v = 0 for every row (all n rows, C columns).
        kernel_res_ok = True
        for idx in range(n):
            a0, a1 = allrows[idx]
            acc0 = acc1 = 0
            for col in range(C):
                if v0[col] or v1[col]:
                    pro = jmul((a0[col], a1[col]), (v0[col], v1[col]))
                    acc0 ^= pro[0]
                    acc1 ^= pro[1]
            if acc0 or acc1:
                kernel_res_ok = False
                break
        nonzero_cols = [col for col in range(C) if v0[col] or v1[col]]
        degA = max([col for col in nonzero_cols if col <= ds], default=-1)
        dcols = [col - ds for col in nonzero_cols if col > ds]
        degD = max(dcols, default=0)
        STATS["kernel_verify_entries"] = n * len(nonzero_cols)
        bump("verification_checks", 1)
        print(f"  baseline kernel: nonpivot column j0={j0} (A/D offset "
              f"{j0 if j0<=ds else 'D_'+str(j0-ds)}), support size={len(nonzero_cols)}, "
              f"degA={degA}, degD={degD}, M*v=0 verified={kernel_res_ok}.")
        assert kernel_res_ok
    else:
        print(f"  baseline kernel: {len(missing_cols)} nonpivot columns; "
              f"explicit basis vector extraction skipped (kappa={kappa}).")

    # ------------------------------------------------------------------
    # Cmat = M_F[:,Q] * B^{-1}: one systematic parity-check row per f in F.
    # H = [Cmat | I_h] (columns ordered P then F), so only h*r entries stored.
    # ------------------------------------------------------------------
    t_mm0 = time.time()
    col0 = [[0] * h for _ in range(r)]
    col1 = [[0] * h for _ in range(r)]
    mm_scalar = 0
    mm_vec = 0
    mm_attempt_bound = h * r * r
    for fl, gi in enumerate(F_idx):
        arow0, arow1 = allrows[gi]
        a0row = [arow0[j] for j in Q_cols]
        a1row = [arow1[j] for j in Q_cols]
        c0 = [0] * r
        c1 = [0] * r
        for k in range(r):
            a0 = a0row[k]
            a1 = a1row[k]
            if a0 == 0 and a1 == 0:
                continue
            la0, la1 = log[a0], log[a1]
            la1d = log[dm[a1]]
            la01 = log[a0 ^ a1]
            lb0, lb1 = logI0[k], logI1[k]
            c0 = [x ^ exp[la0 + a] ^ exp[la1d + b]
                  for x, a, b in zip(c0, lb0, lb1)]
            c1 = [x ^ exp[la1 + a] ^ exp[la01 + b]
                  for x, a, b in zip(c1, lb0, lb1)]
            mm_scalar += r
            mm_vec += 1
        for p in range(r):
            col0[p][fl] = c0[p]
            col1[p][fl] = c1[p]
    t_mm = time.time() - t_mm0
    STATS["parity_matmul_scalar_updates"] = mm_scalar
    STATS["parity_matmul_vec_updates"] = mm_vec
    STATS["parity_entries_stored"] = r * h
    STATS["parity_identity_entries"] = h
    print(f"Parity-check generation Cmat=M_F[:,Q]*B^-1: {h}x{r} = {h*r} "
          f"J-entries, time={t_mm:.3f}s.")
    print(f"  charge: vector updates={mm_vec}, J-scalar multiply-adds={mm_scalar} "
          f"(full-loop bound h*r^2={mm_attempt_bound}); H=[Cmat|I_h] stores "
          f"{r*h}+{h}={r*h+h} of {h*n} J-entries ({100*(r*h+h)/(h*n):.2f}%).")

    # Verify c_f * M_P = row_f for three free rows across all C columns.
    Pfull0 = [allrows[i][0] for i in P_idx]
    Pfull1 = [allrows[i][1] for i in P_idx]
    logP0 = [[log[v] for v in row] for row in Pfull0]
    logP1 = [[log[v] for v in row] for row in Pfull1]
    ver_scalar = 0
    for fl_check in (0, 17, h - 1):
        cf0 = [col0[p][fl_check] for p in range(r)]
        cf1 = [col1[p][fl_check] for p in range(r)]
        out0 = [0] * C
        out1 = [0] * C
        for k in range(r):
            a0, a1 = cf0[k], cf1[k]
            if a0 == 0 and a1 == 0:
                continue
            la0, la1 = log[a0], log[a1]
            la1d = log[dm[a1]]
            la01 = log[a0 ^ a1]
            lb0, lb1 = logP0[k], logP1[k]
            out0 = [x ^ exp[la0 + a] ^ exp[la1d + b]
                    for x, a, b in zip(out0, lb0, lb1)]
            out1 = [x ^ exp[la1 + a] ^ exp[la01 + b]
                    for x, a, b in zip(out1, lb0, lb1)]
            ver_scalar += C
        gi = F_idx[fl_check]
        rf0, rf1 = allrows[gi]
        if out0 != rf0 or out1 != rf1:
            raise AssertionError("sample parity row recovery failed")
    STATS["sample_parity_verify_scalar_updates"] = ver_scalar
    bump("verification_checks", 3)
    print(f"  sample recovery c_f*M_P=row_f verified on 3 free rows x {C} cols "
          f"(scalar ops={ver_scalar}).")

    # ------------------------------------------------------------------
    # Stream normalized dense columns; exact collision resolution + sort.
    # Identity columns (free F) need no materialization or pair enumeration:
    # they are standard basis vectors e_f, nonzero and pairwise projectively
    # distinct for h>=2; a dense column can collide with one only if weight 1.
    # ------------------------------------------------------------------
    def fnv1a64(seq):
        hval = 1469598103934665603
        mask = (1 << 64) - 1
        for v in seq:
            hval ^= v
            hval = (hval * 1099511628211) & mask
        return hval

    t_c0 = time.time()
    zero_dense = []
    weight_one = []
    exact_collisions = []
    collision_classes = []
    digest_buckets = {}
    digest_hits = 0
    exact_compares = 0
    canon_cols = []
    norm_scalar = 0
    for p in range(r):
        v0 = col0[p]
        v1 = col1[p]
        first = -1
        for j in range(h):
            if v0[j] or v1[j]:
                first = j
                break
        if first < 0:
            zero_dense.append(p)
            continue
        inv = jin((v0[first], v1[first]))
        i0, i1 = inv
        li0, li1 = log[i0], log[i1]
        li1d = log[dm[i1]]
        li01 = log[i0 ^ i1]
        lv0 = [log[v] for v in v0]
        lv1 = [log[v] for v in v1]
        n0 = [exp[li0 + a] ^ exp[li1d + b] for a, b in zip(lv0, lv1)]
        n1 = [exp[li1 + a] ^ exp[li01 + b] for a, b in zip(lv0, lv1)]
        norm_scalar += 4 * h  # each J mult = 4 k-products in tower coordinates
        packed = tuple(a | (b << 12) for a, b in zip(n0, n1))
        assert packed[first] == 1
        nz_count = 0
        nz_pos = -1
        for j, val in enumerate(packed):
            if val:
                nz_count += 1
                nz_pos = j
        if nz_count == 1:
            weight_one.append((p, nz_pos, packed[nz_pos]))
        dg = fnv1a64(packed)
        if dg in digest_buckets:
            digest_hits += 1
            for qidx, old in digest_buckets[dg]:
                exact_compares += 1
                if old == packed:
                    exact_collisions.append((qidx, p))
                    collision_classes.append((qidx, p))
            digest_buckets[dg].append((p, packed))
        else:
            digest_buckets[dg] = [(p, packed)]
        canon_cols.append((p, packed))
    t_cert = time.time() - t_c0
    STATS["normalize_scalar_ops"] = norm_scalar
    STATS["dense_columns_streamed"] = r
    STATS["dense_zero_columns"] = len(zero_dense)
    STATS["dense_weight_one_columns"] = len(weight_one)
    STATS["digest_bucket_hits"] = digest_hits
    STATS["exact_tuple_compares_stream"] = exact_compares
    STATS["exact_dense_collisions"] = len(exact_collisions)

    # Independent exact sort-adjacency check of the 256 canonical tuples.
    t_s0 = time.time()
    sorted_items = sorted(canon_cols, key=lambda item: item[1])
    sorted_adjacent_equal = 0
    for i in range(len(sorted_items) - 1):
        if sorted_items[i][1] == sorted_items[i + 1][1]:
            sorted_adjacent_equal += 1
    t_sort = time.time() - t_s0
    # Also resolve any digest bucket with >1 item exactly (redundant but explicit).
    bucket_multi = sum(1 for v in digest_buckets.values() if len(v) > 1)
    bucket_exact_duplicates = 0
    for items in digest_buckets.values():
        if len(items) > 1:
            for i in range(len(items) - 1):
                if items[i][1] == items[i + 1][1]:
                    bucket_exact_duplicates += 1
    STATS["sort_time_s"] = round(t_sort, 4)

    print()
    print("Streamed normalized parity-check columns (exact certificate):")
    print(f"  dense pivot columns streamed: {len(canon_cols)}/{r}; "
          f"zero dense columns={len(zero_dense)}; weight-one dense "
          f"columns={len(weight_one)}.")
    print(f"  normalization: first nonzero coordinate inverted and scaled over "
          f"h={h} entries; charge r*h={r*h} J-scalar multiplications = "
          f"4*r*h={4*r*h} k-products (counter={norm_scalar}).")
    print(f"  streaming digest buckets: FNV-1a-64 deterministic; bucket hits="
          f"{digest_hits}; exact tuple compares={exact_compares}; "
          f"exact dense collisions={len(exact_collisions)}.")
    print(f"  exact sort of {len(canon_cols)} canonical tuples: time={t_sort:.3f}s; "
          f"adjacent equal pairs={sorted_adjacent_equal}; "
          f"multi-item digest buckets={bucket_multi}; "
          f"exact duplicate pairs in buckets={bucket_exact_duplicates}.")
    print(f"  free/identity columns: h={h} standard basis vectors e_f, all "
          f"nonzero and pairwise projectively distinct (h>=2); no pair "
          f"enumeration; dense-vs-identity collision possible only if dense "
          f"weight=1 (found {len(weight_one)}).")
    assert not zero_dense and not weight_one and not exact_collisions
    assert sorted_adjacent_equal == 0 and bucket_exact_duplicates == 0
    total_pairs = n * (n - 1) // 2
    print(f"  RESULT: all n={n} parity-check columns are nonzero and pairwise "
          f"projectively distinct.")
    print(f"          All C({n},2)={total_pairs} two-erasure pairs are safe "
          f"without enumerating pairs.")
    bump("verification_checks", 1)

    # ------------------------------------------------------------------
    # Negative controls over J itself (duplicated, scalar-multiple, zero).
    # ------------------------------------------------------------------
    hneg = 3
    c0 = [(1, 0), (0, 1), (1, 1)]
    alpha = (0, 1)  # beta = t
    c1 = [jmul(alpha, v) for v in c0]
    c2 = [(0, 0)] * hneg
    c3 = c0[:]
    c4 = [(0, 1), (1, 0), (0, 1)]
    neg_cols = [c0, c1, c2, c3, c4]
    nb = len(neg_cols)
    z_neg, c_neg = j_certificate(neg_cols, jin, jmul)
    unsafe_direct_j = []
    for i in range(nb):
        for j in range(i + 1, nb):
            rows = [[neg_cols[i][rr], neg_cols[j][rr]] for rr in range(hneg)]
            rk = rank_j_small(rows, 2, jin, jmul)
            if rk < 2:
                unsafe_direct_j.append((i, j))
    # Criterion over J columns.
    canon_j = []
    for col in neg_cols:
        first = next((rr for rr, v in enumerate(col) if v != (0, 0)), -1)
        if first < 0:
            canon_j.append(None)
        else:
            iv = jin(col[first])
            canon_j.append(tuple(jmul(v, iv) for v in col))
    unsafe_crit_j = []
    for i in range(nb):
        for j in range(i + 1, nb):
            if (canon_j[i] is None or canon_j[j] is None
                    or canon_j[i] == canon_j[j]):
                unsafe_crit_j.append((i, j))
    assert unsafe_direct_j == unsafe_crit_j and z_neg == [2]
    assert (0, 1) in c_neg and (0, 3) in c_neg and len(unsafe_direct_j) == 7
    print()
    print("Negative controls over J itself (3x5 H; direct rank vs certificate):")
    print(f"  scalar multiple pair (0,1): rank={rank_j_small([[neg_cols[0][rr], neg_cols[1][rr]] for rr in range(3)], 2, jin, jmul)}; "
          f"duplicate pair (0,3): rank={rank_j_small([[neg_cols[0][rr], neg_cols[3][rr]] for rr in range(3)], 2, jin, jmul)}; "
          f"zero column (2): zero flagged={z_neg}")
    print(f"  direct unsafe pairs={unsafe_direct_j}; criterion unsafe pairs="
          f"{unsafe_crit_j}; exact agreement={unsafe_direct_j == unsafe_crit_j}; "
          f"collisions={c_neg}.")
    bump("verification_checks", 1)

    # ------------------------------------------------------------------
    # Cost summary and stopping verdict.
    # ------------------------------------------------------------------
    print()
    print("=" * 78)
    print("SECTION 3. COST ACCOUNTING, RESOURCE BOUND, AND STOPPING VERDICT")
    print("=" * 78)
    print("Field construction charge:")
    print(f"  k=F_2^12: primitive 0x1053; exp table 5*4095={5*4095} cells "
          f"(cyclic length 4095 + zero sentinel), log 4096, trace 4096, "
          f"delta={K.delta}, delta-mul 4096; setup ~0.004s.")
    print("  J=F_2^24 = k[t]/(t^2+t+delta): tower pairs (a0,a1); no 2^24-sized "
          "log/exp table;")
    print("  J multiply = 4 k-products (one delta table lookup folded in); "
          "inverse via norm in k.")
    print("  Omega enumeration: 4095 nonzero z tests; Hasse/curve margins "
          "checked exactly.")
    print("Baseline matrix/kernel/parity-check charge:")
    print(f"  M_Omega entries: n*C={STATS['M_entries']}; row builds="
          f"{STATS['matrix_build_calls']}; build time={t_build:.3f}s.")
    print(f"  rank row-echelon: r={r}/{C}, kappa={kappa}, h={h}; "
          f"vector updates={elim_vec}, J-scalar updates={elim_scalar} "
          f"({4*elim_scalar} k-mults); time={t_rank:.3f}s.")
    print(f"  B inverse ({r}x{r}): vector updates={inv_vec}, J-scalar updates="
          f"{inv_scalar} ({4*inv_scalar} k-mults); time={t_inv:.3f}s; "
          f"exact I*B check {check_scalar} J-scalar updates, time={t_chk:.3f}s.")
    print(f"  Cmat=M_F[:,Q]*B^-1: {h}x{r} stored J-entries; vector updates="
          f"{mm_vec}, J-scalar updates={mm_scalar} ({4*mm_scalar} k-mults); "
          f"time={t_mm:.3f}s.")
    print(f"  implicit H=[Cmat|I_h]: {r*h+h} stored J-entries vs full h*n="
          f"{h*n} ({100*(r*h+h)/(h*n):.2f}%); dense-column normalization "
          f"k-products={norm_scalar}; time={t_cert:.3f}s.")
    print(f"  exact sorting/collision resolution: sort time={t_sort:.3f}s; "
          f"digest bucket hits={digest_hits}; exact tuple compares="
          f"{exact_compares}; exact dense collisions={len(exact_collisions)}; "
          f"sorted adjacent equal={sorted_adjacent_equal}.")
    print(f"  verification checks={STATS['verification_checks']}.")
    print("Explicit resource bound for this exact certificate:")
    print(f"  field arithmetic: k-tables O(q) with q=s^2=4096; tower J no large table;")
    print(f"  time: build {t_build:.3f}s + rank {t_rank:.3f}s + inverse "
          f"{t_inv:.3f}s + I*B check {t_chk:.3f}s + Cmat {t_mm:.3f}s + "
          f"normalize/sort {t_cert+t_sort:.3f}s + controls <0.2s = "
          f"{time.time()-T0:.3f}s total.")
    print(f"  operation cap: O(n C^2 + r^3 + n C) J-operations; measured "
          f"J-scalar multiply-adds = rank {elim_scalar} + inverse "
          f"{inv_scalar} + check {check_scalar} + Cmat {mm_scalar} = "
          f"{elim_scalar+inv_scalar+check_scalar+mm_scalar} (4 k-mults each).")
    print(f"  memory: M_Omega {n*C} J-pairs, inverse {r*r} J-pairs, Cmat "
          f"{h*r} J-pairs; no h*n materialization.")
    print()
    print("Stopping verdict:")
    print("  [PROVEN] two-erasure criterion: E={i,j} safe iff H columns h_i,h_j")
    print("           are nonzero and projectively distinct (rank H_E=2).")
    print("  [EXACT]  at d=2,s=64, n=2024, C=257, r=256 (kappa=1), h=1768:")
    print("           streamed 256 dense normalized columns + 1768 identity")
    print("           columns; 0 zero columns, 0 weight-one columns,")
    print("           0 exact projective collisions; all 2047276 pairs safe.")
    print("  [TOY]    small-field exhaustive direct-rank comparisons and J")
    print("           duplicate/scalar/zero controls agree exactly.")
    print("  No counterexample found. The computation stops at the explicit")
    print("  resource bound above after certifying all pairs without")
    print("  enumerating C(n,2) pairs. This is a parameter-specific binary-field")
    print("  parity-check certificate, separate from exponent uniqueness; no")
    print("  O(n^(1/3)), sub-rho, practical ECDLP, or generic-curve claim.")
    print()
    print(f"Total internal runtime: {time.time()-T0:.3f} s")
    return True


if __name__ == "__main__":
    ok1 = section_small_fields()
    ok2 = section_margins_and_actual()
    if not (ok1 and ok2):
        raise SystemExit(1)
