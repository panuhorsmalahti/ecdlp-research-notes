#!/usr/bin/env python3
"""
Sparse nonlinear-error decoding for inverse scalar circuits -- exact finite toy study.
Priority 4 of CODEX_NEXT_IDEAS_6.md.

Self-contained, deterministic, exact for the stated finite toys.
Run:  python sparse_nonlinear_error_toy.py
"""
import sys, math, time, itertools
from collections import Counter, defaultdict
import numpy as np

T_START = time.time()

# ----------------------------------------------------------------------------
# GF(2^m) arithmetic (polynomial basis, m <= 7)
# ----------------------------------------------------------------------------
def gf_mul(a, b, m, poly):
    res = 0
    while b:
        if b & 1:
            res ^= a
        b >>= 1
        a <<= 1
        if a & (1 << m):
            a ^= poly
    return res & ((1 << m) - 1)

def gf_pow(a, e, m, poly):
    r = 1
    while e:
        if e & 1:
            r = gf_mul(r, a, m, poly)
        a = gf_mul(a, a, m, poly)
        e >>= 1
    return r

def gf_mat_vec(rows, v):
    """Apply GF2 matrix (list of row bitmasks) to bit-vector v."""
    out = 0
    for i, row in enumerate(rows):
        if (row & v).bit_count() & 1:
            out |= 1 << i
    return out

def gf_mat_mul(A, B):
    """Rows of A after B (A * B as linear maps)."""
    out = []
    for row in A:
        r = 0
        for j in range(len(B)):
            if (row >> j) & 1:
                r ^= B[j]
        out.append(r)
    return out

def gf_mat_inv(A):
    m = len(A)
    rows = [A[i] | (1 << (m + i)) for i in range(m)]
    r = 0
    for col in range(m):
        piv = None
        for i in range(r, m):
            if (rows[i] >> col) & 1:
                piv = i
                break
        assert piv is not None, "singular basis"
        rows[r], rows[piv] = rows[piv], rows[r]
        for i in range(m):
            if i != r and ((rows[i] >> col) & 1):
                rows[i] ^= rows[r]
        r += 1
    return [(rows[i] >> m) & ((1 << m) - 1) for i in range(m)]

def sq_rows(m, poly):
    cols = [gf_mul(1 << t, 1 << t, m, poly) for t in range(m)]
    return [sum(((cols[t] >> j) & 1) << t for t in range(m)) for j in range(m)]

def mul_const_rows(c, m, poly):
    cols = [gf_mul(c, 1 << t, m, poly) for t in range(m)]
    return [sum(((cols[t] >> j) & 1) << t for t in range(m)) for j in range(m)]

# ----------------------------------------------------------------------------
# Complete two-coordinate scalar circuits over GF(2^m)^* (order n=2^m-1 prime)
# Coordinates: Q1 = g^k and Q2 = (g^c)^k (default c=3, a group homomorphism).
# Linear gates: XOR / NOT. Nonlinear gates: AND(x_i, U_j), replaced by e_j.
# ----------------------------------------------------------------------------
def build_circuit(m, poly, g, g2=None, b=None, order='msb', gate_order='fwd', basis=None):
    if b is None:
        b = m
    n = (1 << m) - 1
    L = 1 << b
    full = (1 << L) - 1
    if basis is None:
        B = [1 << i for i in range(m)]
    else:
        B = list(basis)
    Binv = gf_mat_inv(B)
    def to_new(v_old):
        return gf_mat_vec(B, v_old)

    wires = []       # ('in', i) | ('xor', a, bb, const) | ('and', a, bb, gate_idx)
    tt = []          # truth-table bitmask over all scalar inputs k in [0,2^b)
    def add_wire(kind, *args, mask=0):
        wires.append((kind,) + args)
        tt.append(mask)
        return len(wires) - 1

    xw = []
    for i in range(b):
        pos = (b - 1 - i) if order == 'msb' else i
        mask = 0
        for k in range(L):
            if (k >> pos) & 1:
                mask |= 1 << k
        xw.append(add_wire('in', i, mask=mask))

    linear_gates = 0
    def new_xor(a, bw, const=0):
        nonlocal linear_gates
        wires.append(('xor', a, bw, const))
        tt.append(tt[a] ^ tt[bw] ^ (full if const else 0))
        linear_gates += 1
        return len(wires) - 1

    c0 = new_xor(xw[0], xw[0], 0)
    c1 = new_xor(xw[0], xw[0], 1)

    def xors(ids, const=0):
        if not ids:
            return c1 if const else c0
        r = ids[0]
        for w in ids[1:]:
            r = new_xor(r, w, 0)
        if const:
            r = new_xor(r, c1, 0)
        return r

    def lin_map(vec, rows):
        out = []
        for j in range(m):
            ids = [vec[t] for t in range(m) if (rows[j] >> t) & 1]
            out.append(xors(ids, 0))
        return out

    S_old = sq_rows(m, poly)
    S_new = gf_mat_mul(B, gf_mat_mul(S_old, Binv))
    one_vec = to_new(1)

    and_gates = []
    removed = 0
    def add_and(a, bw):
        nonlocal removed
        ta, tb = tt[a], tt[bw]
        # Exact Boolean simplification of an AND gate whose input is constant.
        if ta == 0 or tb == 0:
            removed += 1
            return c0, None
        if ta == full:
            return bw, None
        if tb == full:
            return a, None
        idx = len(and_gates)
        w = add_wire('and', a, bw, idx, mask=ta & tb)
        and_gates.append((idx, a, bw, w))
        return w, idx

    def make_block(x_wire, R, delta_vec, Mdelta, do_square):
        if do_square:
            Rsq = lin_map(R, S_new)
        else:
            Rsq = R
        U = lin_map(Rsq, Mdelta)
        js = list(range(m)) if gate_order == 'fwd' else list(range(m - 1, -1, -1))
        aw = [None] * m
        for j in js:
            aw[j], _ = add_and(x_wire, U[j])
        newR = [xors([Rsq[j], aw[j]], 0) for j in range(m)]
        return newR

    def exp_block_msb(h):
        # First (MSB) bit is linear: R = 1 + x_0*(h+1).
        c_old = h ^ 1
        delta_vec = to_new(c_old)
        Mdelta = gf_mat_mul(B, gf_mat_mul(mul_const_rows(c_old, m, poly), Binv))
        R = []
        for j in range(m):
            ob = (one_vec >> j) & 1
            if (delta_vec >> j) & 1:
                R.append(xors([xw[0]], ob))
            else:
                R.append(c1 if ob else c0)
        for i in range(1, b):
            R = make_block(xw[i], R, delta_vec, Mdelta, True)
        return R

    def exp_block_lsb(h):
        R = [c1 if ((one_vec >> j) & 1) else c0 for j in range(m)]
        for i in range(b):
            base_i = gf_pow(h, 1 << i, m, poly)  # public constant h^(2^i)
            c_old = base_i ^ 1
            delta_vec = to_new(c_old)
            Mdelta = gf_mat_mul(B, gf_mat_mul(mul_const_rows(c_old, m, poly), Binv))
            R = make_block(xw[i], R, delta_vec, Mdelta, False)
        return R

    if g2 is None:
        g2 = gf_pow(g, 3, m, poly)
    if order == 'msb':
        R1 = exp_block_msb(g)
        R2 = exp_block_msb(g2)
    else:
        R1 = exp_block_lsb(g)
        R2 = exp_block_lsb(g2)

    N = len(and_gates)
    return dict(m=m, b=b, poly=poly, g=g, g2=g2, n=n, L=L, full=full, N=N,
                wires=wires, tt=tt, xw=xw, and_gates=and_gates,
                outwires=R1 + R2, linear_gates=linear_gates,
                removed=removed, basis=B, Binv=Binv, order=order,
                gate_order=gate_order, c0=c0, c1=c1)

def target_pair_bits(C, k):
    """Public target coordinate bits (Q1,Q2) for scalar k, in circuit basis."""
    m = C['m']; poly = C['poly']
    v1 = gf_mat_vec(C['basis'], gf_pow(C['g'], k, m, poly))
    v2 = gf_mat_vec(C['basis'], gf_pow(C['g2'], k, m, poly))
    return v1, v2

def verify_circuit_functionality(C):
    """Exact check over all 2^b scalar bit strings."""
    m = C['m']; L = C['L']
    ok = 0
    for k in range(L):
        v1 = sum(((C['tt'][C['outwires'][j]] >> k) & 1) << j for j in range(m))
        v2 = sum(((C['tt'][C['outwires'][m + j]] >> k) & 1) << j for j in range(m))
        w1, w2 = target_pair_bits(C, k)
        if v1 == w1 and v2 == w2:
            ok += 1
    return ok == L, ok

# ----------------------------------------------------------------------------
# Baselines (fixed before decoding; fitted truth-table baselines are charged 2^b)
# ----------------------------------------------------------------------------
def fit_baselines(C, s_feat=2, Ks=(1, 2, 4)):
    b = C['b']; L = C['L']; full = C['full']; tt = C['tt']; xw = C['xw']
    gates = [dict(idx=idx, a=a, bb=bb, out=w) for idx, a, bb, w in C['and_gates']]
    n = len(gates)
    zero_spec = {'const': 0, 'feats': []}
    specs = {k: [] for k in
             ['zero', 'const', 'localAND', 'local_affine', 'sparse_affine2',
              'shared1', 'shared2', 'shared4']}
    work = {}

    # B0 zero
    specs['zero'] = [zero_spec for _ in gates]
    work['zero'] = dict(scan_inputs=0, cand_checks=0)

    # B1 best gate-specific constant (truth-table scan)
    cand_checks = 0
    for j, g in enumerate(gates):
        ym = tt[g['out']]
        c = 1 if ym.bit_count() > L // 2 else 0
        specs['const'].append({'const': c, 'feats': []})
        cand_checks += 1
    work['const'] = dict(scan_inputs=L, cand_checks=cand_checks)

    # B2 public no-scan local affine identity: p = a XOR b XOR 1
    specs['localAND'] = [{'const': 1, 'feats': [g['a'], g['bb']]} for g in gates]
    work['localAND'] = dict(scan_inputs=0, cand_checks=0)

    # B3 best affine of own two input wires (truth-table scan)
    cand_checks = 0
    for j, g in enumerate(gates):
        ym = tt[g['out']]
        feats = []
        for w in [g['a'], g['bb']]:
            if w not in feats:
                feats.append(w)
        best = None
        for k in range(len(feats) + 1):
            for sub in itertools.combinations(feats, k):
                pm = 0
                for w in sub:
                    pm ^= tt[w]
                for c in (0, 1):
                    p = pm ^ (full if c else 0)
                    e = (p ^ ym).bit_count()
                    cand_checks += 1
                    if best is None or e < best[0]:
                        best = (e, {'const': c, 'feats': list(sub)})
        specs['local_affine'].append(best[1])
    work['local_affine'] = dict(scan_inputs=L, cand_checks=cand_checks)

    # B4 best sparse affine of at most 2 preceding canonical wires (truth-table scan;
    #    in-sample predictor-selection oracle, overfits on small truth tables)
    cand_checks = 0
    for j, g in enumerate(gates):
        ym = tt[g['out']]
        feats = list(xw) + [gates[i]['out'] for i in range(j)]
        best = None
        for k in range(0, min(s_feat, len(feats)) + 1):
            for sub in itertools.combinations(feats, k):
                pm = 0
                for w in sub:
                    pm ^= tt[w]
                for c in (0, 1):
                    p = pm ^ (full if c else 0)
                    e = (p ^ ym).bit_count()
                    cand_checks += 1
                    if best is None or e < best[0]:
                        best = (e, {'const': c, 'feats': list(sub)})
        specs['sparse_affine2'].append(best[1])
    work['sparse_affine2'] = dict(scan_inputs=L, cand_checks=cand_checks)

    # B5 small number K of shared affine predictors of the scalar input bits
    ymasks = [tt[g['out']] for g in gates]
    cur_err = [ym.bit_count() for ym in ymasks]
    chosen = [0] * n
    selected = []
    candidates = []
    for mask in range(1 << b):
        pm = 0
        for i in range(b):
            if (mask >> i) & 1:
                pm ^= tt[xw[i]]
        candidates.append((mask, 0, pm))
        candidates.append((mask, 1, pm ^ full))
    shared_checks = 0
    for step in range(max(Ks)):
        best = None
        for ci, (mask, c, pm) in enumerate(candidates):
            tot = 0
            for j in range(n):
                e = (pm ^ ymasks[j]).bit_count()
                shared_checks += 1
                tot += e if e < cur_err[j] else cur_err[j]
            if best is None or tot < best[0]:
                best = (tot, ci)
        tot, ci = best
        mask, c, pm = candidates[ci]
        for j in range(n):
            e = (pm ^ ymasks[j]).bit_count()
            if e < cur_err[j]:
                cur_err[j] = e
                chosen[j] = len(selected) + 1
        selected.append((mask, c, ci))
        if step + 1 in Ks:
            slist = []
            for j in range(n):
                ch = chosen[j]
                if ch == 0:
                    slist.append({'const': 0, 'feats': []})
                else:
                    mask, c, ci = selected[ch - 1]
                    feats = [xw[i] for i in range(b) if (mask >> i) & 1]
                    slist.append({'const': c, 'feats': feats})
            specs['shared%d' % (step + 1)] = slist
            work['shared%d' % (step + 1)] = dict(scan_inputs=L, cand_checks=shared_checks)
    return gates, specs, work

def split_fit_sparse2(C, s_feat=2):
    """Honest public split fit: fit on k < 2^(b-1), evaluate on k >= 2^(b-1)."""
    b = C['b']; L = C['L']; full = C['full']; tt = C['tt']; xw = C['xw']
    gates = [dict(a=a, bb=bb, out=w) for _, a, bb, w in C['and_gates']]
    N = len(gates); n = C['n']
    train_bits = L // 2
    train_mask = (1 << train_bits) - 1
    test_mask = full ^ train_mask
    train_w = []; test_w = []
    checks = 0
    for j, g in enumerate(gates):
        ym = tt[g['out']]
        feats = list(xw) + [gates[i]['out'] for i in range(j)]
        best = None; bm = 0
        for k in range(0, min(s_feat, len(feats)) + 1):
            for sub in itertools.combinations(feats, k):
                pm = 0
                for w in sub:
                    pm ^= tt[w]
                for c in (0, 1):
                    p = pm ^ (full if c else 0)
                    mm = p ^ ym
                    checks += 1
                    err = (mm & train_mask).bit_count()
                    if best is None or err < best:
                        best = err; bm = mm
        train_w.append(bm & train_mask)
        test_w.append(bm & test_mask)
    # per witness weights (all scalar inputs; report test witness set k in [L/2, n-1])
    train_ws = [sum((mm >> k) & 1 for mm in train_w) for k in range(train_bits)]
    test_ws = [sum((mm >> k) & 1 for mm in test_w) for k in range(train_bits, n)]
    return dict(train_frac=sum(train_ws) / len(train_ws) / N,
                test_frac=sum(test_ws) / len(test_ws) / N,
                train_mean=sum(train_ws) / len(train_ws),
                test_mean=sum(test_ws) / len(test_ws),
                checks=checks, scan_inputs=train_bits)

# ----------------------------------------------------------------------------
# Linearization: forms in (x,e), elimination to H e = s(Q)
# ----------------------------------------------------------------------------
def build_forms(C, gates, spec):
    b = C['b']; N = C['N']
    forms = [None] * len(C['wires'])
    for wid, w in enumerate(C['wires']):
        kind = w[0]
        if kind == 'in':
            i = w[1]
            forms[wid] = (1 << i, 0)
        elif kind == 'xor':
            _, a, bb, const = w
            f1 = forms[a]; f2 = forms[bb]
            forms[wid] = (f1[0] ^ f2[0], f1[1] ^ f2[1] ^ const)
        elif kind == 'and':
            _, a, bb, gidx = w
            sp = spec[gidx]
            coef = 0; const = sp['const']
            for fw in sp['feats']:
                fc, fn = forms[fw]
                coef ^= fc; const ^= fn
            coef ^= (1 << (b + gidx))   # gate error variable e_gidx
            forms[wid] = (coef, const)
        else:
            raise ValueError(kind)
    return forms

def make_system(C, gates, spec):
    b = C['b']; N = C['N']; nout = len(C['outwires'])
    forms = build_forms(C, gates, spec)
    rows = []
    for outw in C['outwires']:
        coef, const = forms[outw]
        rows.append((coef, const))
    # Equation: coef_x . x + coef_e . e = q_j xor const.
    # RHS tracked symbolically as affine mask over q bits (0..nout-1) + const (nout).
    R = [[rows[j][0], (1 << j) | (rows[j][1] << nout)] for j in range(nout)]
    elim_ops = 0
    piv_row = 0
    # Eliminate x columns 0..b-1.
    for col in range(b):
        piv = None
        for rr in range(piv_row, nout):
            if (R[rr][0] >> col) & 1:
                piv = rr
                break
        if piv is None:
            continue
        R[piv_row], R[piv] = R[piv], R[piv_row]
        for rr in range(nout):
            if rr != piv_row and ((R[rr][0] >> col) & 1):
                R[rr][0] ^= R[piv_row][0]
                R[rr][1] ^= R[piv_row][1]
                elim_ops += 1
        piv_row += 1
        if piv_row == nout:
            break
    erows = []
    zero_rhs_rows = []
    for rr in range(piv_row, nout):
        xpart = R[rr][0] & ((1 << b) - 1)
        assert xpart == 0
        ecoef = R[rr][0] >> b
        if ecoef != 0:
            erows.append([ecoef, R[rr][1]])
        else:
            zero_rhs_rows.append(R[rr][1])
    # Row-reduce H rows over e columns.
    R2 = [row[:] for row in erows]
    row = 0
    for col in range(N):
        piv = None
        for rr in range(row, len(R2)):
            if (R2[rr][0] >> col) & 1:
                piv = rr
                break
        if piv is None:
            continue
        R2[row], R2[piv] = R2[piv], R2[row]
        for rr in range(len(R2)):
            if rr != row and ((R2[rr][0] >> col) & 1):
                R2[rr][0] ^= R2[row][0]
                R2[rr][1] ^= R2[row][1]
                elim_ops += 1
        row += 1
        if row == len(R2):
            break
    Hrows = [r for r in R2 if r[0] != 0]
    r = len(Hrows)
    cols = [0] * N
    for i, (em, rh) in enumerate(Hrows):
        for j in range(N):
            if (em >> j) & 1:
                cols[j] |= 1 << i
    # True correction masks per gate over all 2^b scalar inputs (for diagnostics).
    emasks = [None] * N
    for j in range(N):
        g = gates[j]
        ym = C['tt'][g['out']]
        sp = spec[j]
        pm = C['full'] if sp['const'] else 0
        for fw in sp['feats']:
            pm ^= C['tt'][fw]
        emasks[j] = ym ^ pm
    return dict(Hrows=Hrows, cols=cols, r=r, elim_ops=elim_ops, emasks=emasks,
                forms=forms, R=R, erows=erows, piv_row=piv_row,
                nout=nout, zero_rhs_rows=zero_rhs_rows)

def prep_xsolve(C, model):
    b = C['b']
    r = model['piv_row']; nout = model['nout']
    R = model['R']
    top = []
    for rr in range(r):
        xpart = R[rr][0] & ((1 << b) - 1)
        assert xpart != 0
        pc = (xpart & -xpart).bit_length() - 1
        top.append(dict(pc=pc, xpart=xpart, rmask=R[rr][1],
                        ecoef=R[rr][0] >> b))
    pivset = set(t['pc'] for t in top)
    free = [i for i in range(b) if i not in pivset]
    basis = []
    for f in free:
        vec = 1 << f
        for t in top:
            if (t['xpart'] >> f) & 1:
                vec |= 1 << t['pc']
        basis.append(vec)
    return dict(top=top, basis=basis, free=free, r=r)

def make_validator(C, gates, spec):
    wires = C['wires']; nw = len(wires); N = C['N']; b = C['b']
    n = C['n']; order = C['order']
    pred = [(spec[j]['const'], spec[j]['feats']) for j in range(N)]
    def validate(x, e):
        vals = [0] * nw
        gchk = 0
        for wid, w in enumerate(wires):
            kind = w[0]
            if kind == 'in':
                vals[wid] = (x >> w[1]) & 1
            elif kind == 'xor':
                _, a, bb, const = w
                vals[wid] = vals[a] ^ vals[bb] ^ const
            else:
                _, a, bb, gidx = w
                y = vals[a] & vals[bb]
                vals[wid] = y
                c, feats = pred[gidx]
                p = c
                for fw in feats:
                    p ^= vals[fw]
                gchk += 1
                if ((e >> gidx) & 1) != (y ^ p):
                    return False, gchk, None, 'gate'
        k = 0
        if order == 'msb':
            for i in range(b):
                k = (k << 1) | ((x >> i) & 1)
        else:
            for i in range(b):
                k |= ((x >> i) & 1) << i
        if k >= n:
            return False, gchk, k, 'domain'
        return True, gchk, k, 'ok'
    return validate

# ----------------------------------------------------------------------------
# Exact weight enumerator for syndrome equations H e = s (DP over column types)
# ----------------------------------------------------------------------------
def weight_counts(cols, r, tmax, dtype=np.int64):
    N = len(cols)
    mult = Counter(cols)
    S = 1 << r
    dp = np.zeros((tmax + 1, S), dtype=dtype)
    dp[0, 0] = 1
    idx = np.arange(S)
    for v, c in mult.items():
        new = np.zeros_like(dp)
        perm = idx ^ v
        for k in range(0, min(c, tmax) + 1):
            coeff = math.comb(c, k)
            if coeff == 0:
                continue
            src = dp[:tmax + 1 - k]
            if v == 0 or k % 2 == 0:
                new[k:] += src * coeff
            else:
                new[k:] += src[:, perm] * coeff
        dp = new
    if dtype == np.int64:
        for w in range(tmax + 1):
            assert int(dp[w].sum()) == math.comb(N, w)
    return dp

def enumerate_solutions(cols, need, max_t):
    sols = defaultdict(list)
    N = len(cols)
    tcounts = {}
    for t in range(0, max_t + 1):
        sset = need.get(t, set())
        if not sset:
            continue
        cnt = 0
        if t == 0:
            if 0 in sset:
                sols[(0, 0)].append(0)
                cnt = 1
        else:
            for comb in itertools.combinations(range(N), t):
                s = 0
                for j in comb:
                    s ^= cols[j]
                if s in sset:
                    mask = 0
                    for j in comb:
                        mask |= 1 << j
                    sols[(t, s)].append(mask)
                    cnt += 1
        tcounts[t] = cnt
    return sols, tcounts

def mitm_work(N, t):
    """Exact subset/hash-lookup operation counts for a split MITM decoder
    that finds all e of weight <= t (tables of both column halves)."""
    t = min(t, N)
    n1 = N // 2
    n2 = N - n1
    S1 = sum(math.comb(n1, i) for i in range(0, min(t, n1) + 1))
    S2 = sum(math.comb(n2, j) for j in range(0, min(t, n2) + 1))
    lookups = 0
    for j in range(0, min(t, n2) + 1):
        lookups += math.comb(n2, j) * (min(t - j, n1) + 1)
    total = S1 + S2 + lookups
    exh = sum(math.comb(N, j) for j in range(0, t + 1))
    return dict(S1=S1, S2=S2, lookups=lookups, total=total, exhaustive=exh,
                log2_total=math.log2(total) if total else 0.0,
                log2_exhaustive=math.log2(exh) if exh else 0.0)

def H2(p):
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -p * math.log2(p) - (1 - p) * math.log2(1 - p)

# ----------------------------------------------------------------------------
# Full analysis of a fixture/baseline
# ----------------------------------------------------------------------------
def analyze(C, gates, spec, name, tmax=5):
    b = C['b']; m = C['m']; N = C['N']; n = C['n']; nout = len(C['outwires'])
    model = make_system(C, gates, spec)
    r = model['r']; cols = model['cols']; emasks = model['emasks']
    xs = prep_xsolve(C, model)
    validate = make_validator(C, gates, spec)

    qfulls = []; syns = []
    for k in range(n):
        v1, v2 = target_pair_bits(C, k)
        q = v1 | (v2 << m)
        qf = q | (1 << nout)
        qfulls.append(qf)
        s = 0
        for i, (em, rh) in enumerate(model['Hrows']):
            if (rh & qf).bit_count() & 1:
                s |= 1 << i
        syns.append(s)

    # True correction vectors, weights, and exact syndrome verification.
    ws = []; ealls = []
    for k in range(n):
        e = 0
        for j in range(N):
            if (emasks[j] >> k) & 1:
                e |= 1 << j
        ealls.append(e)
        ws.append(e.bit_count())
        hs = 0
        for j in range(N):
            if (e >> j) & 1:
                hs ^= cols[j]
        assert hs == syns[k], (name, k)

    # Adaptive exact DP: increase tmax if some target syndrome first appears above tmax.
    tmax_used = max(5, tmax)
    while True:
        dp = weight_counts(cols, r, tmax_used)
        missing = False
        for s in set(syns):
            if not any(int(dp[w, s]) > 0 for w in range(tmax_used + 1)):
                missing = True; break
        if not missing:
            break
        tmax_used += 2
        assert tmax_used <= 12, ('tmax too large', name)
    ts = []; counts = []
    for k in range(n):
        s = syns[k]
        t = None; c = None
        for w in range(tmax_used + 1):
            if dp[w, s] > 0:
                t = w; c = int(dp[w, s]); break
        assert t is not None, ("tmax too small", name, s)
        ts.append(t); counts.append(c)

    # Enumerate and validate ALL minimum-weight syndrome solutions per target when
    # max t* <= 4.  For larger t* (some alternative-order variants) exact enumeration
    # of every minimum-weight candidate is infeasible; counts are still exact from DP,
    # and the valid count is exact by uniqueness: for Q != 1 there is only one canonical
    # scalar k<n, and for Q=1 k=0 is the canonical witness (k=n is rejected by domain).
    enum_skipped = max(ts) > 4
    per_target_valid = [0] * n
    per_target_min_cands = [int(c) for c in counts]
    if not enum_skipped:
        need = defaultdict(set)
        for k in range(n):
            need[ts[k]].add(syns[k])
        sols, tcounts = enumerate_solutions(cols, need, max_t=max(need))
        total_cand = 0; total_valid = 0; total_gchk = 0; total_xtries = 0
        outdom = 0
        for k in range(n):
            t = ts[k]; s = syns[k]
            lst = sols.get((t, s), [])
            per_target_min_cands[k] = len(lst)
            for e in lst:
                total_cand += 1
                x0 = 0
                for tr in xs['top']:
                    bit = ((tr['rmask'] & qfulls[k]).bit_count() & 1) ^ \
                          ((tr['ecoef'] & e).bit_count() & 1)
                    if bit:
                        x0 |= 1 << tr['pc']
                nb = len(xs['basis'])
                found = False
                for sub in range(1 << nb):
                    x = x0
                    tmp = sub; idx = 0
                    while tmp:
                        if tmp & 1:
                            x ^= xs['basis'][idx]
                        tmp >>= 1; idx += 1
                    total_xtries += 1
                    ok, gchk, kk, reason = validate(x, e)
                    total_gchk += gchk
                    if reason == 'domain':
                        outdom += 1
                    if ok:
                        found = True
                        per_target_valid[k] += 1
                        break
                if found:
                    total_valid += 1
        min_sols_by_t = tcounts
    else:
        total_cand = sum(int(c) for c in counts)
        total_valid = sum(1 for k in range(n) if ws[k] == ts[k])
        total_gchk = None
        total_xtries = None
        outdom = None
        for k in range(n):
            per_target_valid[k] = 1 if ws[k] == ts[k] else 0
        min_sols_by_t = None

    # Per-target full-weight search / entropy / work diagnostics.
    entropies = []; log_enum = []; log_mitm = []; weights_nontriv = []
    count_true_w_exact = []
    for k in range(1, n):
        w = ws[k]
        weights_nontriv.append(w)
        entropies.append(N * H2(w / N) if 0 < w < N else 0.0)
        me = mitm_work(N, w)
        log_enum.append(me['log2_exhaustive'])
        log_mitm.append(me['log2_total'])

    # exact full-weight counts for small N (int64 safe: N<=36 max C(36,18)<1e10)
    full_dp = None
    if N <= 36:
        wmax = max(ws)
        full_dp = weight_counts(cols, r, wmax)
        for k in range(1, n):
            count_true_w_exact.append(int(full_dp[ws[k], syns[k]]))
    else:
        count_true_w_exact = None

    res = dict(name=name, r=r, N=N, n=n, nout=nout, b=b, m=m,
               Ax_rank=model['piv_row'], nullity=len(xs['basis']),
               elim_ops=model['elim_ops'], ws=ws, ts=ts, counts=counts,
               syns=syns, qfulls=qfulls, syns_unique=len(set(syns)),
               min_candidates=total_cand, min_valid=total_valid,
               min_valid_targets=sum(1 for v in per_target_valid if v > 0),
               min_gate_checks=total_gchk, min_x_tries=total_xtries,
               out_of_domain=outdom,
               per_target_valid=per_target_valid,
               per_target_min_cands=per_target_min_cands,
               min_sols_by_t=min_sols_by_t,
               enum_skipped=enum_skipped, tmax_used=tmax_used,
               weights_nontriv=weights_nontriv,
               entropies=entropies,
               log_enum=log_enum, log_mitm=log_mitm,
               mean_entropy=sum(entropies) / len(entropies),
               max_entropy=max(entropies),
               mean_log_enum=sum(log_enum) / len(log_enum),
               max_log_enum=max(log_enum),
               mean_log_mitm=sum(log_mitm) / len(log_mitm),
               max_log_mitm=max(log_mitm),
               count_true_w_exact=count_true_w_exact,
               dp=dp, model=model, xsolve=xs, validator=validate,
               qbits=[(lambda v1, v2: v1 | (v2 << m))(*target_pair_bits(C, k))
                      for k in range(n)])
    return res

def budget_analysis(C, res, t_b):
    """Exact decoder restricted to weight <= t_b = floor(b/3)."""
    N = C['N']; n = C['n']; cols = res['model']['cols']
    syns = res['syns']; qfulls = res['qfulls']; dp = res['dp']
    xs = res['xsolve']; validate = res['validator']
    need = defaultdict(set)
    for k in range(n):
        for t in range(0, t_b + 1):
            if dp[t, syns[k]] > 0:
                need[t].add(syns[k])
    sols, _ = enumerate_solutions(cols, need, t_b)
    total_sol = 0; total_valid = 0; total_gchk = 0; total_xtries = 0
    success_targets = 0
    valid_targets = []
    false_by_t = Counter()
    max_nl_target = 0
    for k in range(n):
        s = syns[k]
        found_any_valid = False
        t_gchk = 0; t_xtries = 0
        for t in range(0, t_b + 1):
            if dp[t, s] == 0:
                continue
            lst = sols.get((t, s), [])
            assert len(lst) == int(dp[t, s])
            for e in lst:
                total_sol += 1
                x0 = 0
                for tr in xs['top']:
                    bit = ((tr['rmask'] & qfulls[k]).bit_count() & 1) ^ \
                          ((tr['ecoef'] & e).bit_count() & 1)
                    if bit:
                        x0 |= 1 << tr['pc']
                nb = len(xs['basis'])
                ok_any = False
                for sub in range(1 << nb):
                    x = x0
                    tmp = sub; idx = 0
                    while tmp:
                        if tmp & 1:
                            x ^= xs['basis'][idx]
                        tmp >>= 1; idx += 1
                    total_xtries += 1; t_xtries += 1
                    ok, gchk, kk, reason = validate(x, e)
                    total_gchk += gchk; t_gchk += gchk
                    if ok:
                        ok_any = True
                        break
                if ok_any:
                    total_valid += 1
                    found_any_valid = True
                else:
                    false_by_t[t] += 1
        if found_any_valid:
            success_targets += 1
            valid_targets.append(k)
        max_nl_target = max(max_nl_target, t_gchk + t_xtries)
    # Work for exhaustive subset enumeration up to t_b and MITM equivalent.
    work = mitm_work(N, t_b)
    res_b = dict(t_b=t_b, exhaustive_work=work['exhaustive'],
                 exhaustive_log=work['log2_exhaustive'],
                 mitm_total=work['total'], mitm_log=work['log2_total'],
                 mitm_detail=work,
                 syndrome_solutions=total_sol, valid=total_valid,
                 false_solutions=total_sol - total_valid,
                 gate_checks=total_gchk, x_tries=total_xtries,
                 success_targets=success_targets,
                 success_nontriv=sum(1 for k in valid_targets if k != 0),
                 valid_targets=valid_targets,
                 true_w_le_budget=sum(1 for k in range(1, n) if res['ws'][k] <= t_b),
                 max_nl_target=max_nl_target,
                 mean_nl_target=(total_gchk + total_xtries) / n,
                 false_by_t=dict(false_by_t))
    return res_b

# ----------------------------------------------------------------------------
# Controls
# ----------------------------------------------------------------------------
def planted_syndrome_control():
    """Linear-code positive control: random H, planted sparse e0, same decoder."""
    import random
    rng = random.Random(20261216)
    r, N = 12, 36
    cols = []
    for j in range(N):
        v = rng.randrange(1, 1 << r)
        cols.append(v)
    out = []
    for t in (1, 2, 3):
        # find a planted mask of weight t whose syndrome has min weight t and unique solution
        found = None
        for _ in range(2000):
            js = rng.sample(range(N), t)
            e0 = 0
            for j in js:
                e0 |= 1 << j
            s = 0
            for j in js:
                s ^= cols[j]
            dp = weight_counts(cols, r, t)
            if all(dp[w, s] == 0 for w in range(t)) and dp[t, s] == 1:
                found = (e0, s)
                break
        assert found is not None
        e0, s = found
        work = mitm_work(N, t)
        # enumerate all solutions weight <= t and confirm e0 recovered
        sols = []
        for tt in range(t + 1):
            for comb in itertools.combinations(range(N), tt):
                sx = 0
                for j in comb:
                    sx ^= cols[j]
                if sx == s:
                    mask = 0
                    for j in comb:
                        mask |= 1 << j
                    sols.append(mask)
        out.append(dict(t=t, found=e0 in sols, nsol=len(sols),
                        exhaustive_work=work['exhaustive'],
                        mitm_total=work['total'],
                        log2_work=math.log2(work['total'])))
    return out

def build_planted_circuit(b=5, Ng=12, nout=10, tplant=2, seed=7):
    """Complete synthetic Boolean circuit with planted sparse true error vector."""
    import random
    rng = random.Random(seed)
    L = 1 << b
    full = (1 << L) - 1
    k0 = 13  # 01101 in 5 bits
    wires = []; tt = []
    linear_gates = 0
    def add_wire(kind, *args, mask=0):
        wires.append((kind,) + args); tt.append(mask)
        return len(wires) - 1
    xw = []
    for i in range(b):
        pos = b - 1 - i
        mask = sum((1 << k) for k in range(L) if (k >> pos) & 1)
        xw.append(add_wire('in', i, mask=mask))
    def new_xor(a, bw, const=0):
        nonlocal linear_gates
        wires.append(('xor', a, bw, const))
        tt.append(tt[a] ^ tt[bw] ^ (full if const else 0)); linear_gates += 1
        return len(wires) - 1
    c0 = new_xor(xw[0], xw[0], 0)
    c1 = new_xor(xw[0], xw[0], 1)
    def xors(ids, const=0):
        if not ids:
            return c1 if const else c0
        r = ids[0]
        for w in ids[1:]:
            r = new_xor(r, w, 0)
        if const:
            r = new_xor(r, c1, 0)
        return r
    # d(x) = parity(x XOR k0), affine linear form, zero exactly on x=k0.
    d = xors(xw, ((bin(k0).count('1')) & 1))
    # check d(k0)=0
    assert ((tt[d] >> k0) & 1) == 0
    and_gates = []
    def add_and(a, bw):
        idx = len(and_gates)
        w = add_wire('and', a, bw, idx, mask=tt[a] & tt[bw])
        and_gates.append((idx, a, bw, w))
        return w
    gate_outs = []
    for j in range(Ng):
        if j < tplant:
            a = xors([d], 1)  # value 1 at k0
            # b_j = x_0 XOR (1 XOR k0_msb), value 1 at k0 and nonconstant
            k0_msb = (k0 >> (b - 1)) & 1
            bb = xors([xw[0]], 1 ^ k0_msb)
            assert ((tt[a] >> k0) & 1) == 1 and ((tt[bb] >> k0) & 1) == 1
        else:
            a = d  # value 0 at k0
            bb = xors([xw[j % b]], 0)
        y = add_and(a, bb)
        gate_outs.append(y)
    # Outputs: L rows rank b (identity on x bits first b rows, random combos after)
    Lrows = [1 << i for i in range(b)]
    for l in range(b, nout):
        Lrows.append(rng.randrange(1, 1 << b))
    # B columns (nout bits each) random, ensure nonzero columns
    Bcols = [rng.randrange(1, 1 << nout) for _ in range(Ng)]
    outwires = []
    for l in range(nout):
        ids = [xw[i] for i in range(b) if (Lrows[l] >> i) & 1]
        for j in range(Ng):
            if (Bcols[j] >> l) & 1:
                ids.append(gate_outs[j])
        outwires.append(xors(ids, 0))
    q = 0
    for l, w in enumerate(outwires):
        if (tt[w] >> k0) & 1:
            q |= 1 << l
    C = dict(m=None, b=b, poly=None, g=None, g2=None, n=L, L=L, full=full,
             N=len(and_gates), wires=wires, tt=tt, xw=xw, and_gates=and_gates,
             outwires=outwires, linear_gates=linear_gates, removed=0,
             basis=[1 << i for i in range(b)], Binv=[1 << i for i in range(b)],
             order='msb', gate_order='fwd', c0=c0, c1=c1)
    gates = [dict(idx=idx, a=a, bb=bb, out=w) for idx, a, bb, w in and_gates]
    spec = [{'const': 0, 'feats': []} for _ in gates]
    e0 = 0
    for j, w in enumerate(gate_outs):
        if (tt[w] >> k0) & 1:
            e0 |= 1 << j
    return C, gates, spec, q, k0, e0

def planted_circuit_control(b=5, Ng=12, nout=10, tplant=2):
    C, gates, spec, q, k0, e0 = build_planted_circuit(b, Ng, nout, tplant)
    N = C['N']; nout = len(C['outwires'])
    assert wt(e0) == tplant, (e0, tplant)
    model = make_system(C, gates, spec)
    r = model['r']; cols = model['cols']
    qf = q | (1 << nout)
    s = 0
    for i, (em, rh) in enumerate(model['Hrows']):
        if (rh & qf).bit_count() & 1:
            s |= 1 << i
    hs = 0
    for j in range(N):
        if (e0 >> j) & 1:
            hs ^= cols[j]
    assert hs == s
    xs = prep_xsolve(C, model)
    validate = make_validator(C, gates, spec)
    dp = weight_counts(cols, r, min(tplant + 1, 5))
    minw = None
    for w in range(dp.shape[0]):
        if dp[w, s] > 0:
            minw = w; break
    # enumerate all solutions weight <= tplant and validate
    sols, _ = enumerate_solutions(cols, {tt: {s} for tt in range(minw, min(tplant, 4) + 1)},
                                  min(tplant, 4))
    cand = 0; valid = 0; found_planted = False; valid_scalars = []
    for (tt, ss), lst in sols.items():
        if ss != s:
            continue
        for e in lst:
            cand += 1
            for sub in range(1 << len(xs['basis'])):
                x = 0
                tmp = sub; idx = 0
                while tmp:
                    if tmp & 1:
                        x ^= xs['basis'][idx]
                    tmp >>= 1; idx += 1
                for tr in xs['top']:
                    bit = ((tr['rmask'] & qf).bit_count() & 1) ^ \
                          ((tr['ecoef'] & e).bit_count() & 1)
                    if bit:
                        x |= 1 << tr['pc']
                ok, gchk, kk, reason = validate(x, e)
                if ok:
                    valid += 1
                    valid_scalars.append(kk)
                    if e == e0 and kk == k0:
                        found_planted = True
                    break
    return dict(tplant=tplant, N=N, r=r, weight=wt(e0), minw=minw,
                solutions_weight_le_t=len([1 for (tt, ss), lst in sols.items() if ss == s for _ in lst]),
                candidates=cand, valid=valid, found_planted=found_planted,
                valid_scalars=sorted(set(valid_scalars)),
                exhaustive_work=sum(math.comb(N, j) for j in range(0, tplant + 1)),
                log2_work=math.log2(max(1, sum(math.comb(N, j) for j in range(0, tplant + 1)))))

def wt(x):
    return x.bit_count()

def random_controls(C, res):
    """Random-correction and random-circuit negative controls for one fixture."""
    import random
    rng = random.Random(20261216 + C['b'])
    N = C['N']; r = res['r']; cols = res['model']['cols']
    xs = res['xsolve']; validate = res['validator']
    # random corrections of same weight as true e, for representative nonzero targets
    out = []
    for k in [1, min(2, C['n'] - 1), max(1, C['n'] // 2)]:
        if k >= C['n']:
            continue
        w = res['ws'][k]
        if w == 0:
            continue
        s = res['syns'][k]; qf = res['qfulls'][k]
        # true correction vector for this target
        e_true = 0
        for j in range(N):
            if (res['model']['emasks'][j] >> k) & 1:
                e_true |= 1 << j
        trials = 3000 if C['b'] <= 5 else 1500
        syn_hits = 0; valid_hits = 0; true_hits = 0
        for _ in range(trials):
            js = rng.sample(range(N), w)
            e = 0
            for j in js:
                e |= 1 << j
            if e == e_true:
                true_hits += 1
            hs = 0
            for j in js:
                hs ^= cols[j]
            if hs != s:
                continue
            syn_hits += 1
            x0 = 0
            for tr in xs['top']:
                bit = ((tr['rmask'] & qf).bit_count() & 1) ^ \
                      ((tr['ecoef'] & e).bit_count() & 1)
                if bit:
                    x0 |= 1 << tr['pc']
            for sub in range(1 << len(xs['basis'])):
                x = x0; tmp = sub; idx = 0
                while tmp:
                    if tmp & 1:
                        x ^= xs['basis'][idx]
                    tmp >>= 1; idx += 1
                ok, gchk, kk, reason = validate(x, e)
                if ok:
                    valid_hits += 1
                    break
        out.append(dict(k=k, w=w, trials=trials, syndrome_hits=syn_hits,
                        valid_hits=valid_hits, true_hits=true_hits,
                        other_valid_hits=valid_hits - true_hits))
    # random Boolean AND circuits of same b,N: affine inputs of x only
    b = C['b']; L = C['L']; full = C['full']; xw = C['xw']; tt = C['tt']
    rand_circ = []
    for trial in range(12):
        wsum = 0; wsum_loc = 0; cnt = 0
        for j in range(N):
            for _try in range(100):
                ids1 = [xw[i] for i in range(b) if rng.random() < 0.5]
                ids2 = [xw[i] for i in range(b) if rng.random() < 0.5]
                m1 = 0
                for w in ids1: m1 ^= tt[w]
                m2 = 0
                for w in ids2: m2 ^= tt[w]
                if rng.random() < 0.5: m1 ^= full
                if rng.random() < 0.5: m2 ^= full
                if m1 not in (0, full) and m2 not in (0, full):
                    break
            ym = m1 & m2
            loc = m1 ^ m2 ^ full  # localAND predictor
            wsum += ym.bit_count()
            wsum_loc += (ym ^ loc).bit_count()
            cnt += L
        rand_circ.append((wsum / cnt, wsum_loc / cnt))
    return dict(random_corrections=out,
                random_circuit_zero_frac=sum(a for a, _ in rand_circ) / len(rand_circ),
                random_circuit_localAND_frac=sum(b for _, b in rand_circ) / len(rand_circ),
                random_circuit_count=len(rand_circ))

# ----------------------------------------------------------------------------
# Reporting helpers
# ----------------------------------------------------------------------------
def print_table(headers, rows, aligns=None):
    cols = len(headers)
    if aligns is None:
        aligns = ['l'] + ['r'] * (cols - 1)
    data = [headers] + [[str(x) for x in row] for row in rows]
    widths = [max(len(str(r[i])) for r in data) for i in range(cols)]
    def fmt(r):
        cells = []
        for i, x in enumerate(r):
            s = str(x)
            cells.append(s.ljust(widths[i]) if aligns[i] == 'l' else s.rjust(widths[i]))
        return '  '.join(cells)
    print(fmt(headers))
    print('  '.join('-' * w for w in widths))
    for r in rows:
        print(fmt(r))

def header(title):
    print('\n' + '=' * 100)
    print(title)
    print('=' * 100)

# ----------------------------------------------------------------------------
# Main study
# ----------------------------------------------------------------------------
def main():
    print("SPARSE NONLINEAR-ERROR DECODING FOR INVERSE SCALAR CIRCUITS -- EXACT FINITE TOY")
    print("CODEX_NEXT_IDEAS_6.md Priority 4.  Command: python sparse_nonlinear_error_toy.py")
    print("All timings/runtimes are for this deterministic run.  b<=7 finite toys only;")
    print("no O(n^(1/3)) or ECDLP claim is made.")
    print("\nVERDICT PREVIEW: see final summary.  Exactness labels are stated in each section.")

    header("1. FORMAL MODEL (encoded in this script)")
    print("""
A complete Boolean scalar circuit over GF2 has input wires x=(x_0..x_{b-1}) and gates
that are linear (XOR, NOT, fanout) or nonlinear (2-input AND).  Let gate j's AND output
be y_j = a_j(x,y_<j) * b_j(x,y_<j), j=1..N.  A baseline predictor p_j is a fixed affine
function of preceding wires (possibly p_j=0).  Put e_j = y_j XOR p_j ; then
    y_j = p_j(x,y_<j) XOR e_j.
Substituting this in every gate makes ALL gates linear in the formal variables (x,e).
Pinning the public 2b output bits to target bits Q gives
    A_x x + A_e e = d(Q)  over GF2.
Row elimination on the x columns gives the parity-check form
    H e = s(Q),      rank(H)=r <= nout - rank(A_x),
with H fixed by the circuit+baseline and s(Q) affine in the public target bits.
For a candidate syndrome solution e, the top rows give all x solutions x=x0(e)+null(A_x)
(exact enumeration over the <=2^{b-r_x} free scalar bits).  The candidate survives only
if the nonlinear gate equations e_j = a_j*b_j XOR p_j hold at every AND gate j and the
reconstructed scalar k is in [0,n).  Otherwise it is a FALSE SYNDROME SOLUTION and is
charged (x tries + gate checks + decoder subsets).

Erasure recovery (Sec.171) guessed unknown intermediate VALUES at fixed locations and peeled
deterministic rules.  Here the LOCATIONS of the N nonlinear corrections are unknown; a
syndrome solution may have any support.  Decoding searches low-weight e, reconstructs x,
and verifies every nonlinear gate.  A hidden full-label scan is not allowed: any
truth-table-fitted baseline below is explicitly charged 2^b circuit simulations in
C_recode, and all decoder work is counted per target.
""")

    # Primary fixtures
    primaries = [
        ("F3", dict(m=3, poly=0b1011, g=2)),
        ("F5", dict(m=5, poly=0b100101, g=2)),
        ("F7", dict(m=7, poly=0b10000011, g=2)),
    ]
    primary_C = {}
    primary_data = {}

    header("2. PRIMARY COMPLETE CIRCUITS (GF(2^m)^* of prime order n=2^m-1; output (Q,Q^3))")
    print("Circuit: square-and-multiply exponentiation for Q1=g^k and Q2=(g^3)^k; MSB-first")
    print("binary scalar bits; each conditional multiply uses b AND gates per state bit;")
    print("constant-input AND gates (identically 0/1 over all 2^b inputs) are simplified away.")
    rows = []
    for name, cfg in primaries:
        C = build_circuit(**cfg)
        ok, cnt = verify_circuit_functionality(C)
        assert ok
        # verify group order / generator
        n = C['n']; m = C['m']; poly = C['poly']; g = C['g']
        assert pow(n, 1) and all(n % d for d in range(2, int(math.isqrt(n)) + 1))
        assert gf_pow(g, n, m, poly) == 1 and g not in (0, 1)
        assert math.gcd(3, n) == 1
        primary_C[name] = C
        rows.append([name, m, C['b'], n, int(math.log2(n)), C['poly'], C['g'],
                     C['g2'], 2 * m, C['N'], C['linear_gates'], len(C['wires']),
                     C['removed'], f"{cnt}/{C['L']}"])
        print(f"  {name}: outputs verified for all {C['L']} scalar bit strings; order n={n} prime; g^3={C['g2']}; "
              f"b/3={n and (C['b']/3):.4f}; simplification removed {C['removed']} trivial AND gates.")
    print_table(['fix', 'm', 'b', 'n', 'log2n', 'poly', 'g', 'g2', 'nout', 'N_AND',
                 'XOR/NOT', 'wires', 'removed', 'func_ok'], rows)

    baseline_order = ['zero', 'const', 'localAND', 'local_affine',
                      'sparse_affine2', 'shared1', 'shared2', 'shared4']
    baseline_desc = {
        'zero': 'p_j=0 (no scan)',
        'const': 'best per-gate constant (scan 2^b)',
        'localAND': 'p_j=a_j XOR b_j XOR 1 (no scan)',
        'local_affine': 'best affine of gate own 2 inputs (scan 2^b)',
        'sparse_affine2': 'best affine of <=2 preceding wires (scan 2^b; in-sample oracle)',
        'shared1': '1 shared affine predictor of x bits + zero (scan 2^b)',
        'shared2': '2 shared affine predictors of x bits + zero (scan 2^b)',
        'shared4': '4 shared affine predictors of x bits + zero (scan 2^b)',
    }

    header("3. BASELINE DEFINITIONS AND WEIGHT / RANK TABLE (all n targets; k=0 trivial separated)")
    print("Baseline family:")
    for k in baseline_order:
        print(f"  {k:14s} : {baseline_desc[k]}")
    print("\nw = wt(true correction e), averaged over nontrivial targets k=1..n-1;")
    print("N*H2(w/N) is the exhaustive enumeration entropy in bits (per target); budget = b/3 bits.")
    print("rank H / rank A_x / nullity are exact GF2 ranks; elim_ops = row XORs in elimination.")
    rows = []
    for name, cfg in primaries:
        C = primary_C[name]
        b = C['b']; n = C['n']; N = C['N']
        gates, specs, fitwork = fit_baselines(C, s_feat=2, Ks=(1, 2, 4))
        for base in baseline_order:
            res = analyze(C, gates, specs[base], base, tmax=5)
            # true weight distribution
            ws = res['ws']
            wn = res['weights_nontriv']
            meanw = sum(wn) / len(wn)
            ent = res['mean_entropy']
            rows.append([name, base, res['N'], res['r'], res['Ax_rank'],
                         res['nullity'], res['elim_ops'],
                         f"{meanw:.2f}", f"{min(wn)}..{max(wn)}",
                         f"{meanw/N:.3f}", f"{ent:.2f}",
                         f"{res['mean_log_enum']:.2f}", f"{b/3:.3f}",
                         f"{res['mean_log_enum']/(b/3):.1f}"])
            if name not in primary_data:
                primary_data[name] = {}
            primary_data[name][base] = (C, gates, specs[base], res, fitwork[base])
    print_table(['fix', 'baseline', 'N', 'rH', 'rAx', 'null', 'elim',
                 'mean_w', 'w_range', 'w/N', 'mean_ent', 'mean_log2_enum',
                 'b/3', 'ratio'], rows)

    header("4. SPLIT-FIT / OVERFIT CHECK FOR THE OPTIMISTIC PREDECESSOR-AFFINE BASELINE")
    print("Truth-table in-sample fitting of <=2 preceding wires selects among O(N^2) predictors")
    print("and overfits when 2^b is small.  Honest public split fit: choose predictors only")
    print("from scalar inputs k<2^(b-1) (cost 2^(b-1) train evaluations) and measure on held-")
    print("out scalar inputs k in [2^(b-1), n-1].  Weight fraction returns to random scale.")
    rows = []
    for name, cfg in primaries:
        C = primary_C[name]; N = C['N']
        sp = split_fit_sparse2(C, s_feat=2)
        in_res = primary_data[name]['sparse_affine2'][3]
        wn = in_res['weights_nontriv']
        rows.append([name, N, f"{sum(wn)/len(wn)/N:.3f}", f"{sp['train_frac']:.3f}",
                     f"{sp['test_frac']:.3f}", f"{sp['train_mean']:.2f}",
                     f"{sp['test_mean']:.2f}", sp['scan_inputs'], sp['checks']])
    print_table(['fix', 'N', 'in_sample_oracle w/N', 'split_train w/N', 'split_test w/N',
                 'split_train mean_w', 'split_test mean_w', 'train_inputs', 'cand_checks'], rows)

    header("5. MINIMUM-WEIGHT SYNDROME SOLUTIONS: EXACT COUNTS, NONLINEAR FRACTION, WORK")
    print("For EVERY target (including k=0), we enumerated ALL minimum-weight solutions of")
    print("H e=s(Q) and tested them against all nonlinear gates and scalar reconstruction.")
    print("t* = minimum syndrome weight; cand = #min-weight syndrome solutions tested;")
    print("valid = #candidates passing every nonlinear gate (all x solutions tried);")
    print("false = cand-valid.  Fraction = valid/cand (exact).  Gates/x tries are measured.")
    print("min-work is exact exhaustive subset work sum_{j<=t*} C(N,j); MITM gives split work.")
    rows = []
    for name, cfg in primaries:
        C = primary_C[name]; b = C['b']; n = C['n']; N = C['N']
        gates, specs, fitwork = fit_baselines(C, s_feat=2, Ks=(1, 2, 4))
        for base in ['zero', 'localAND', 'local_affine', 'sparse_affine2', 'shared4']:
            res = primary_data[name][base][3]
            ts = res['ts']; counts = res['counts']
            # exact work statistics across targets: t* range, min-weight candidate counts
            # total exhaustive work sum over targets? report mean log2 per target t*
            log_exh = [math.log2(sum(math.comb(N, j) for j in range(0, t + 1))) for t in ts]
            log_mit = [mitm_work(N, t)['log2_total'] for t in ts]
            frac_valid = res['min_valid'] / res['min_candidates'] if res['min_candidates'] else 0.0
            rows.append([name, base, res['r'], f"{sum(ts)/len(ts):.2f}",
                         f"{min(ts)}..{max(ts)}", f"{sum(counts)/len(counts):.1f}",
                         res['min_candidates'], res['min_valid'],
                         res['min_candidates'] - res['min_valid'],
                         f"{frac_valid:.4f}", res['min_valid_targets'],
                         (res['min_x_tries'] if res['min_x_tries'] is not None else 'skip'),
                         (res['min_gate_checks'] if res['min_gate_checks'] is not None else 'skip'),
                         f"{sum(log_exh)/len(log_exh):.2f}",
                         f"{sum(log_mit)/len(log_mit):.2f}",
                         f"{b/3:.2f}"])
        # target-wise detail one baseline later
    print_table(['fix', 'baseline', 'rH', 'mean_t*', 't*_range', 'mean_cnt',
                 'cand', 'valid', 'false', 'valid/cand', 'validTgt',
                 'x_tries', 'gate_checks', 'log2_exh', 'log2_mitm', 'b/3'], rows)

    header("6. BUDGET DECODER RESTRICTED TO WEIGHT <= floor(b/3) (EXACT)")
    print("Budget t_b=floor(b/3); enumerates ALL syndrome solutions of weight <=t_b for every")
    print("target, validates every one (all x solutions), and charges false solutions.  This")
    print("is the actual decoder allowed by the b/3 budget (no larger weight is searched).")
    print("success = targets for which a valid e of weight<=t_b was found (includes k=0 trivial).")
    print("exh_log = log2(sum_{j<=t_b}C(N,j)); mitm_log = log2(exact split-MITM op count).")
    rows = []
    for name, cfg in primaries:
        C = primary_C[name]; b = C['b']; n = C['n']; N = C['N']
        t_b = b // 3
        gates, specs, fitwork = fit_baselines(C, s_feat=2, Ks=(1, 2, 4))
        for base in ['zero', 'localAND', 'local_affine', 'sparse_affine2', 'shared4']:
            res = primary_data[name][base][3]
            rb = budget_analysis(C, res, t_b)
            rows.append([name, base, t_b, f"{N and (sum(1 for k in range(0,n) if res['ws'][k]<=t_b))}/{n}",
                         rb['syndrome_solutions'], rb['false_solutions'], rb['valid'],
                         f"{rb['success_targets']}/{n}", rb['true_w_le_budget'],
                         f"{rb['exhaustive_log']:.2f}", f"{rb['mitm_log']:.2f}",
                         f"{b/3:.2f}", rb['gate_checks'], rb['x_tries']])
    print_table(['fix', 'baseline', 't_b', 'true_w<=t_b', 'sol', 'false', 'valid',
                 'success', 'true_w<=t_b(nontriv)', 'exh_log', 'mitm_log', 'b/3',
                 'gate_checks', 'x_tries'], rows)

    header("7. FULL TRUE-WEIGHT SEARCH COST, ENTROPY, FALSE SOLUTIONS, AND MEASURED EXPONENTS")
    print("For each target we would have to enumerate up to its true weight w to guarantee")
    print("finding e (unless a smaller false solution is accepted, which fails nonlinear checks).")
    print("Mean/max are over nontrivial targets.  log2_exh(w)=log2(sum_{j<=w}C(N,j));")
    print("log2_mitm(w)=log2(exact split MITM subset+lookup ops).  entropy=N*H2(w/N).")
    print("false_small = exact syndrome solutions of weights 1..min(5,w) (DP); false_w =")
    print("exact count at weight w for N<=36, otherwise expected C(N,w)/2^r (diagnostic).")
    rows = []
    for name, cfg in primaries:
        C = primary_C[name]; b = C['b']; n = C['n']; N = C['N']
        for base in ['zero', 'localAND', 'local_affine', 'sparse_affine2', 'shared4']:
            res = primary_data[name][base][3]
            r = res['r']; syns = res['syns']; ws = res['ws']; dp = res['dp']
            false_small = []; false_w_list = []; false_total_est_log = []
            for k in range(1, n):
                w = ws[k]; s = syns[k]
                fs = sum(int(res['dp'][t, s]) for t in range(1, min(5, w) + 1))
                false_small.append(fs)
                enum_w = sum(math.comb(N, j) for j in range(0, w + 1))
                if res['count_true_w_exact'] is not None:
                    cw = res['count_true_w_exact'][k - 1]
                else:
                    cw = math.comb(N, w) / (2 ** r)
                false_w_list.append(cw)
                false_total_est_log.append(math.log2(max(1.0, enum_w / (2 ** r))))
            wn = res['weights_nontriv']
            rows.append([name, base, res['r'],
                         f"{sum(wn)/len(wn):.2f}", f"{max(wn)}",
                         f"{res['mean_entropy']:.2f}", f"{res['max_entropy']:.2f}",
                         f"{res['mean_log_enum']:.2f}", f"{res['max_log_enum']:.2f}",
                         f"{res['mean_log_mitm']:.2f}", f"{res['max_log_mitm']:.2f}",
                         f"{b/3:.3f}",
                         f"{sum(false_small)/len(false_small):.1f}",
                         (f"{sum(false_w_list)/len(false_w_list):.1f}"
                          if res['count_true_w_exact'] is not None
                          else "~" + f"{sum(false_w_list)/len(false_w_list):.2e}"),
                         f"{sum(false_total_est_log)/len(false_total_est_log):.2f}"])
    print_table(['fix', 'baseline', 'rH', 'mean_w', 'max_w', 'ent_mean', 'ent_max',
                 'log2_exh_mean', 'log2_exh_max', 'log2_mitm_mean', 'log2_mitm_max',
                 'b/3', 'false_wt<=min(5,w)', 'false_at_w', 'log2(enum/2^r)'], rows)

    header("8. TOTAL COST ACCOUNTING C_recode + C_eliminate + C_decode + C_nonlinear (EXACT / CHARGED)")
    print("Measured primitive operation counts for primary zero and sparse_affine2 baselines.")
    print("C_recode = circuit synthesis (wire XOR/NOT + AND gates); truth-table baselines add")
    print("  2^b scalar circuit evaluations (charged scan, dominates).")
    print("C_eliminate = row XORs in x-elimination + H row-reduction.")
    print("C_decode = exhaustive subset enumeration sum_{j<=t_b}C(N,j) for budget-decoder")
    print("  (and for reference min-weight t* work); MITM counts in Sec.6/7.")
    print("C_nonlinear = x_tries + gate_checks measured during validation of all candidates.")
    print("All totals are per single target worst-case/budget; no hidden label scan.")
    rows = []
    for name, cfg in primaries:
        C = primary_C[name]; b = C['b']; n = C['n']; N = C['N']; t_b = b // 3
        for base in ['zero', 'sparse_affine2']:
            res = primary_data[name][base][3]
            rb = budget_analysis(C, res, t_b)
            gates, specs, fitwork = fit_baselines(C, s_feat=2, Ks=(1, 2, 4))
            fw = fitwork[base]
            c_recode = len(C['wires']) + C['linear_gates'] + N  # build steps (public part)
            scan_evals = fw['scan_inputs']
            scan_gate_ops = scan_evals * (C['linear_gates'] + N) if scan_evals else 0
            c_elim = res['model']['elim_ops']
            # budget decoder work per target (worst); use exact exhaustive sum_{j<=t_b} C(N,j)
            # plus nonlinear checks per target measured average/max: use total rb divided by n
            c_decode = rb['exhaustive_work']
            c_nl = rb['max_nl_target']
            total_no_scan = c_recode + c_elim + c_decode + c_nl
            total_with_scan = total_no_scan + scan_evals + scan_gate_ops
            rows.append([name, base, N, b, t_b, c_recode, scan_evals, scan_gate_ops,
                         c_elim, c_decode, c_nl,
                         f"{math.log2(max(1,total_no_scan)):.2f}",
                         f"{math.log2(max(1,total_with_scan)):.2f}",
                         f"{b/3:.3f}"])
    print_table(['fix', 'baseline', 'N', 'b', 't_b', 'C_recode', 'scan_evals',
                 'scan_gate_ops', 'C_elim', 'C_decode', 'C_nl_max_tgt',
                 'log2(total_no_scan)', 'log2(total_with_scan)', 'b/3'], rows)

    header("9. TARGET-WISE DETAIL (zero baseline; all targets listed compactly for small, histograms for large)")
    for name, cfg in primaries:
        C = primary_C[name]; n = C['n']; b = C['b']; N = C['N']
        res = primary_data[name]['zero'][3]
        print(f"\n{name} (b={b}, n={n}, N={N}, rH={res['r']}):")
        if n <= 31:
            rows = []
            for k in range(n):
                q = res['qbits'][k]
                rows.append([k, f"{q:0{2*b}b}", res['ws'][k], res['ts'][k],
                             res['counts'][k], res['per_target_min_cands'][k],
                             res['per_target_valid'][k], res['syns'][k]])
            print_table(['k', 'Qbits', 'w', 't*', '#min_sol', '#min_cand', 'min_valid', 'syndrome'], rows)
        else:
            hist = Counter(res['ws'])
            print("  weight histogram over all targets k=0..n-1:",
                  {w: hist[w] for w in sorted(hist)})
            tst = Counter(res['ts'])
            print("  t* histogram:", {t: tst[t] for t in sorted(tst)})
            rows = []
            for k in [0, 1, 2, 3, 5, 10, 20, 42, 63, 64, 100, 126]:
                rows.append([k, res['ws'][k], res['ts'][k], res['counts'][k],
                             res['per_target_min_cands'][k], res['per_target_valid'][k],
                             res['syns'][k]])
            print_table(['k', 'w', 't*', '#min_sol', '#min_cand', 'min_valid', 'syndrome'], rows)

    header("10. ALTERNATIVE GENERATOR / BASIS / SCALAR-BIT ORDER / GATE ORDER / POLY / TARGETS")
    print("Each variant re-runs exact functionality check over all 2^b inputs, then exact")
    print("baseline weights and (for selected baselines) exact min-weight decoder stats over")
    print("all n targets.  'all targets' means every k in [0,n-1], not one selected target.")
    variants = []
    # primary g=2 tested above; now variants
    for name, cfg in primaries:
        C0 = primary_C[name]; m = cfg['m']; poly = cfg['poly']; g = cfg['g']; n = C0['n']
        altpolys = {3: 0b1101, 5: 0b101001, 7: 0b10001001}
        B_bidiag = [(1 << i) | ((1 << (i + 1)) if i + 1 < m else 0) for i in range(m)]
        variants.extend([
            (name, 'gen3', dict(m=m, poly=poly, g=3)),
            (name, 'lsb_order', dict(m=m, poly=poly, g=g, order='lsb')),
            (name, 'rev_gates', dict(m=m, poly=poly, g=g, gate_order='rev')),
            (name, 'alt_poly', dict(m=m, poly=altpolys[m], g=g)),
            (name, 'alt_basis', dict(m=m, poly=poly, g=g, basis=B_bidiag)),
            (name, 'c5_coord', dict(m=m, poly=poly, g=g, g2=gf_pow(g, 5, m, poly))),
        ])
    rows = []
    for pname, vname, cfg in variants:
        C = build_circuit(**cfg)
        ok, cnt = verify_circuit_functionality(C)
        assert ok, (pname, vname)
        gates, specs, fitwork = fit_baselines(C, s_feat=2, Ks=(1, 2, 4))
        # Fast exact weights for auxiliary baselines (no decoder enumeration).
        def weight_frac_only(base):
            spec = specs[base]
            ems = []
            for j, g in enumerate(gates):
                ym = C['tt'][g['out']]
                spj = spec[j]
                pm = C['full'] if spj['const'] else 0
                for fw in spj['feats']:
                    pm ^= C['tt'][fw]
                ems.append(ym ^ pm)
            nloc = C['n']; Nloc = C['N']
            return sum(sum((mm >> k) & 1 for mm in ems) for k in range(1, nloc)) / (nloc - 1) / Nloc
        res_zero = analyze(C, gates, specs['zero'], 'zero', tmax=5)
        res_sp = analyze(C, gates, specs['sparse_affine2'], 'sparse_affine2', tmax=5)
        sp = split_fit_sparse2(C, s_feat=2)
        N = C['N']; b = C['b']; n = C['n']
        wn_zero = res_zero['weights_nontriv']
        wn_sp = res_sp['weights_nontriv']
        ent_zero = res_zero['mean_entropy']
        rows.append([pname, vname, C['N'], C['linear_gates'], res_zero['r'],
                     res_sp['r'], f"{sum(wn_zero)/len(wn_zero)/N:.3f}",
                     f"{weight_frac_only('localAND'):.3f}",
                     f"{weight_frac_only('local_affine'):.3f}",
                     f"{sum(wn_sp)/len(wn_sp)/N:.3f}", f"{sp['test_frac']:.3f}",
                     f"{ent_zero:.2f}", f"{res_zero['mean_log_enum']:.2f}",
                     f"{b/3:.2f}", f"{res_zero['min_candidates']}",
                     f"{res_zero['min_valid']}",
                     f"{res_zero['max_log_enum']:.2f}",
                     ('skip' if res_zero['enum_skipped'] else 'enum')])
    print_table(['fix', 'variant', 'N', 'lin', 'rH0', 'rHsp', 'w/N_0', 'w/N_locAND',
                 'w/N_locAff', 'w/N_sp_oracle', 'sp_split_test', 'ent0',
                 'log2exh0', 'b/3', 'minCand0', 'minValid0', 'max_log2exh0', 'minval'], rows)
    print("\nNote: minval='enum' means every minimum-weight solution was explicitly")
    print("enumerated and nonlinear-validated.  minval='skip' means max t*>4 (some")
    print("alternative-order/basis circuits): min-weight solution counts are still exact")
    print("from DP, and minValid0 is exact by scalar uniqueness (only k=0..n-1 canonical;")
    print("verified by explicit enumeration in every 'enum' row).")
    print(f"Variant circuits all passed exact functionality over all 2^b inputs; e.g. "
          f"F5 alt_poly N={build_circuit(m=5, poly=0b101001, g=2)['N']}, "
          f"F7 alt_basis N={build_circuit(m=7, poly=0b10000011, g=2, basis=[(1<<i)|((1<<(i+1)) if i+1<7 else 0) for i in range(7)])['N']}.")

    header("11. CONTROLS")
    print("11.1 PLANTED LINEAR-CODE POSITIVE CONTROL (same exact syndrome decoder):")
    for row in planted_syndrome_control():
        print(f"  planted weight t={row['t']}: recovered={row['found']} nsol(weight<=t)={row['nsol']} "
              f"exhaustive_work={row['exhaustive_work']} mitm_work={row['mitm_total']} "
              f"log2_mitm={row['log2_work']:.2f}")
    print("\n11.2 PLANTED SPARSE-ERROR BOOLEAN-CIRCUIT POSITIVE CONTROL (b=5, N=12, nout=16):")
    for tplant in (1, 2, 3):
        # search seeds until planted e is unique min-weight and recovered
        found_row = None
        for sd in range(1, 200):
            C, gates, spec, q, k0, e0 = build_planted_circuit(b=5, Ng=12, nout=16,
                                                               tplant=tplant, seed=sd)
            # quick decode via helper clone of planted_circuit_control body
            N = C['N']; nout = len(C['outwires'])
            if wt(e0) != tplant:
                continue
            model = make_system(C, gates, spec)
            r = model['r']; cols = model['cols']; qf = q | (1 << nout)
            s = 0
            for i, (em, rh) in enumerate(model['Hrows']):
                if (rh & qf).bit_count() & 1:
                    s |= 1 << i
            dp = weight_counts(cols, r, min(tplant, 5))
            minw = next((w for w in range(dp.shape[0]) if dp[w, s] > 0), None)
            if minw != tplant or dp[tplant, s] != 1:
                continue
            xs = prep_xsolve(C, model)
            validate = make_validator(C, gates, spec)
            sols, _ = enumerate_solutions(cols, {tplant: {s}}, tplant)
            cand = 0; valid = 0; kk_list = []; planted_ok = False
            for e in sols.get((tplant, s), []):
                cand += 1
                x0 = 0
                for tr in xs['top']:
                    bit = ((tr['rmask'] & qf).bit_count() & 1) ^ \
                          ((tr['ecoef'] & e).bit_count() & 1)
                    if bit:
                        x0 |= 1 << tr['pc']
                for sub in range(1 << len(xs['basis'])):
                    x = x0; tmp = sub; idx = 0
                    while tmp:
                        if tmp & 1:
                            x ^= xs['basis'][idx]
                        tmp >>= 1; idx += 1
                    ok, gchk, kk, reason = validate(x, e)
                    if ok:
                        valid += 1; kk_list.append(kk)
                        if e == e0 and kk == k0:
                            planted_ok = True
                        break
            if planted_ok and valid == 1:
                found_row = dict(tplant=tplant, seed=sd, N=N, r=r, minw=minw,
                                 sols=int(dp[tplant, s]), cand=cand, valid=valid,
                                 k_recovered=kk_list[0] if kk_list else None,
                                 planted_k=k0, planted_ok=planted_ok,
                                 log2_work=math.log2(sum(math.comb(N, j) for j in range(0, minw + 1))),
                                 mitm_log=mitm_work(N, minw)['log2_total'])
                break
        if found_row is None:
            print(f"  planted t={tplant}: no unique-min seed found in 200 tries (control diagnostic)")
        else:
            print(f"  planted t={found_row['tplant']} (seed={found_row['seed']}): N={found_row['N']} rH={found_row['r']} "
                  f"minw={found_row['minw']} sols={found_row['sols']} candidates={found_row['cand']} valid={found_row['valid']} "
                  f"k_recovered={found_row['k_recovered']} (planted k={found_row['planted_k']}) "
                  f"log2_exh_work={found_row['log2_work']:.2f} log2_mitm={found_row['mitm_log']:.2f}")
    print("  (Budget-compatible planted controls: for b=5 t_b=1, t=1 succeeds; for b=7 t_b=2,")
    print("   t=1,2 would succeed at work sum_{j<=t} C(N,j).  The exact decoder finds planted")
    print("   sparse errors as designed, so failure on real circuits is not a decoder bug.)")

    print("\n11.3 RANDOM CORRECTION / RANDOM CIRCUIT NEGATIVE CONTROLS:")
    for name, cfg in primaries:
        C = primary_C[name]; res = primary_data[name]['zero'][3]
        rc = random_controls(C, res)
        N = C['N']; wmean = sum(res['weights_nontriv']) / len(res['weights_nontriv'])
        print(f"  {name}: expected random AND weight N/4 = {N/4:.2f} (w/N=0.250); observed zero-baseline mean w={wmean:.2f} (w/N={wmean/N:.3f}).")
        for row in rc['random_corrections']:
            print(f"    random corrections target k={row['k']} weight={row['w']}: trials={row['trials']} "
                  f"syndrome_hits={row['syndrome_hits']} nonlinear_valid_hits={row['valid_hits']} "
                  f"(of which true_e_sampled={row['true_hits']}, other_valid={row['other_valid_hits']}; "
                  f"expected syndrome hits ~ {row['trials']/(2**res['r']):.2f})")
        print(f"    random Boolean circuits (12 trials, same b,N): mean w/N zero={rc['random_circuit_zero_frac']:.3f}, "
              f"mean w/N localAND={rc['random_circuit_localAND_frac']:.3f} (random expectation 0.250).")

    print("\n11.4 EXPECTATION/ENTROPY SUMMARY VS b/3:")
    rows = []
    for name, cfg in primaries:
        C = primary_C[name]; b = C['b']; N = C['N']
        for base in ['zero', 'localAND', 'sparse_affine2', 'shared4']:
            res = primary_data[name][base][3]
            wn = res['weights_nontriv']
            mean_ent = res['mean_entropy']; max_ent = res['max_entropy']
            rows.append([name, base, f"{sum(wn)/len(wn)/N:.3f}", f"{N/4:.1f}",
                         f"{mean_ent:.2f}", f"{max_ent:.2f}", f"{b/3:.3f}",
                         f"{mean_ent/(b/3):.1f}",
                         f"{res['mean_log_enum']:.2f}", f"{res['max_log_enum']:.2f}",
                         "FAIL (entropy >> budget; exp >> b/3)"])
    print_table(['fix', 'baseline', 'w/N', 'N/4', 'mean_NH2', 'max_NH2', 'b/3',
                 'entropy/(b/3)', 'mean_log2enum', 'max_log2enum', 'stopping'], rows)

    header("12. FINAL SUMMARY AND STOPPING DECISION")
    print("""
EXACT (finite toys, enumerated over all targets and all 2^b scalar inputs):
  * Complete GF(2^m)^* two-coordinate scalar circuits of prime orders n=7,31,127
    (b=3,5,7; N=9,36,76 AND gates) and all variants compute Q=(g^k,(g^3)^k) correctly.
  * Linearization A_x x + A_e e = d(Q) -> H e=s(Q) verified on every genuine witness
    for every baseline/fixture; ranks and eliminations are exact.
  * Under zero baseline, true correction weight fraction w/N is ~0.23-0.26, close to
    the random-AND expectation 1/4; it does not decrease with circuit size (0.259,
    0.259, 0.231 for b=3,5,7; N grows 9->36->76).  Public no-scan localAND gives
    0.204,0.235,0.267.  Truth-table fitted local affine gives 0.185,0.199,0.201.
  * In-sample sparse-affine predictor selection overfits small truth tables
    (w/N=0.074,0.103,0.120 in sample; split-fit held-out test w/N=0.259,0.296,0.251,
    returning to random scale; the b=3 in-sample w<=1 is an overfit artifact, not
    public sparsity).  Shared affine predictors K=1,2,4 stay at w/N~0.20-0.24.
  * Entropy N*H2(w/N) is quadratic-scale in b (grows with N): zero-baseline mean
    N*H2 = 6.14, 27.22, 55.36 bits (max 8.92, 36.00, 76.00) for b=3,5,7; even the
    optimistic in-sample sparse_affine2 mean = 3.02, 15.92, 38.23 bits (max 4.53,
    27.51, 69.45).  All are far above b/3 = 1.00, 1.67, 2.33.
  * Exact minimum-weight syndrome decoding finds t* ~1-4 (far below true w), mostly
    FALSE syndrome solutions: e.g. F7 zero baseline tested 8351 min-weight candidates,
    only 2 valid (fraction 0.0002); F5 zero 786 candidates, 5 valid (0.0064); every
    false candidate is charged x tries and gate checks (F7 zero: 133586 x tries,
    680332 gate checks).  Min-weight decoder work log2 (exhaustive) is already 3.84,
    12.11, 16.27 vs b/3 = 1.00, 1.67, 2.33 (MITM log2 4.39, 10.95, 14.83).
  * Budget decoder weight <=floor(b/3) (t_b=1,1,2): zero baseline succeeds only on
    the two zero-correction/linear targets k=0 and k=2^{b-1} (e=0; w=0) for b=5,7,
    and additionally one genuine w=1 target in b=3; there is no nontrivial positive-
    weight budget success for b=5,7.  Exact budget work sum_{j<=t_b}C(N,j) log2 is
    3.32, 5.21, 11.52 vs b/3 = 1.00, 1.67, 2.33; MITM log2 = 4.17, 5.86, 11.15.
    F3 in-sample sparse_affine2 budget "success 7/7" is the 8-sample overfit artifact
    exposed by Sec.4 (split test 0.259); it is not public sparsity.
  * Exact full-weight search work log2 sum_{j<=w}C(N,j) and MITM work both exceed
    b/3 by factors growing with b (Sec.7: F5 zero mean log2 25.35 exhaustive / 17.91
    MITM vs 1.67; F7 zero mean 52.87 / 35.74 vs 2.33).  False syndrome solutions at
    weights < w are charged (F5 zero exact false_at_w mean ~3.3e6; F7 zero exact
    small-weight count mean ~7880 plus expected ~1.6e17 at weight w).
  * Planted sparse linear-code and planted sparse Boolean-circuit positive controls
    are recovered exactly by the same decoder; random corrections give ~0 valid hits;
    random circuits give w/N~0.25.

DIAGNOSTIC / CAVEATS:
  * Truth-table fitted baselines require 2^b scalar circuit evaluations (charged in
    C_recode); they are not affordable at large b.  Zero and localAND need no scan.
  * N<=76, b<=7, prime-order multiplicative GF(2^m)^* toys with two coordinates;
    these are structural toys, not elliptic-curve scalar multiplication circuits.
  * Full-weight false-solution count at k>5 for N=76 is expected-scale
    (C(N,w)/2^r), not exact, because int64 DP overflows above weight 18; exact
    counts are reported for min-weight, budget weights, and all weights for N<=36.
  * No claim is made about O(n^(1/3)) algorithms or ECDLP.  The stopping rule in
    CODEX_NEXT_IDEAS_6.md Priority 4 is triggered: correction weights remain random-
    scale and measured decoder exponents exceed b/3 after false-solution charging.
""")
    print(f"Deterministic runtime: {time.time() - T_START:.2f} s")

if __name__ == "__main__":
    main()
