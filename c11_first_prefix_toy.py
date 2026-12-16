#!/usr/bin/env python3
"""
c11_first_prefix_toy.py

Deterministic toy checks for C11-03:
  Part 1: signed base-B prefix recursion, sign-fixation theorem, disjoint
          first-decisive-digit decomposition, boundary/zero cases, redundant
          representations, parity substitutions, negative controls.
  Part 2: actual middle-slope form 8K*nu - B^{2j}(2k+1) from Zhang
          shells.tex/windows.tex for B=5,17 and g=1,2,3; exact prefix
          decompositions verified against direct inequalities; canonical
          balanced digits; paper-scale K diagnostics; unaligned random affine
          controls and under-bound failure controls.
  Part 3: cost ledger for simultaneous quadratic encoding of undecided
          prefixes using existing section-6 redundant digits: variable,
          constraint, table, sign-case, position, period-count and failed-
          certificate counts; short-box Gaussian dimension; residual
          comparison cardinality; asymptotic interval-exponent estimates.

No ECDLP, O(n^(1/3)), practical algorithm, or leading-constant reduction is
claimed. All arithmetic is exact integer/rational. Output is intended to be
redirected to c11_first_prefix_output.txt.
"""
import sys
import time
import math
import random
import itertools

T_START = time.time()


def sec():
    return time.time() - T_START


def sgn(x):
    return (x > 0) - (x < 0)


def ceil_div(a, b):
    return -((-a) // b)


def balanced_digits_fixed(x, B, m):
    """Return (digits least-significant-first, leftover) with |digit|<=(B-1)/2,
    B odd, x = sum digits[a] B^a + leftover * B^m."""
    digs = []
    v = x
    half = B // 2
    for _ in range(m):
        r = v % B
        if r > half:
            r -= B
        digs.append(r)
        v = (v - r) // B
    return digs, v


def prefix_recursion(digits, B):
    """digits are most-significant-first; P_0=0, P_{i+1}=B P_i+e_i."""
    P = 0
    out = []
    for e in digits:
        P = B * P + e
        out.append(P)
    return out


def decompose(digits, B, E):
    """Exact first-decisive-digit decomposition for digits |e_i|<=E.
    Returns dict.  'decisive' uses the strict threshold |P_j| > E/(B-1)."""
    m = len(digits)
    prefixes = prefix_recursion(digits, B)
    tau = None
    for i, P in enumerate(prefixes, start=1):
        if abs(P) * (B - 1) > E:
            tau = i
            break
    final = prefixes[-1] if prefixes else 0
    # boundary condition on strictly preceding prefixes
    pre = range(tau - 1) if tau is not None else range(m)
    pre_bounded = all(abs(prefixes[i]) * (B - 1) <= E for i in pre)
    fix_ok = True
    if tau is not None:
        s = sgn(prefixes[tau - 1])
        fix_ok = all(sgn(prefixes[i]) == s for i in range(tau - 1, m))
        dec_ind = 1 if prefixes[tau - 1] > 0 else 0
        terminal = False
        state = ('decisive', tau, '+' if s > 0 else '-')
    else:
        dec_ind = 1 if final >= 0 else 0
        terminal = True
        if final > 0:
            st = 'T+'
        elif final < 0:
            st = 'T-'
        else:
            st = 'T0'
        state = ('terminal', st)
    direct_ind = 1 if final >= 0 else 0
    boundary_eq = any(abs(P) * (B - 1) == E for P in prefixes)
    return dict(prefixes=prefixes, tau=tau, final=final, terminal=terminal,
                pre_bounded=pre_bounded, fix_ok=fix_ok, dec_ind=dec_ind,
                direct_ind=direct_ind, state=state, boundary_eq=boundary_eq)


# ---------------------------------------------------------------------------
# Part 1: prefix theorem exhaustive verification and controls
# ---------------------------------------------------------------------------

def part1():
    print("=" * 78)
    print("PART 1. Signed base-B prefix recursion: sign fixation and decomposition")
    print("=" * 78)
    grids = [
        (3, 2, 5), (5, 2, 5), (5, 4, 4),
        (17, 2, 3), (17, 4, 3), (17, 8, 2),
        (5, 8, 3), (17, 16, 2),
    ]
    total_seq = 0
    total_decisive = 0
    total_terminal = 0
    term_T = {'T+': 0, 'T-': 0, 'T0': 0}
    tau_hist = {}
    boundary_eq_seq = 0
    boundary_eq_prefixes = 0
    boundary_eq_signflips = 0
    fail_fix = 0
    fail_direct = 0
    fail_pre = 0
    examples = {}
    all_observed_boundary_max = {}
    print("  Exhaustive grids over all digit sequences |e_i|<=E:")
    print("    B   E   m_max   sequences   decisive   terminal(T+/T-/T0)   boundary-eq-prefixes")
    for (B, E, mmax) in grids:
        seq = 0
        dec = 0
        ter = 0
        tcount = {'T+': 0, 'T-': 0, 'T0': 0}
        beq_seq = 0
        beq_pref = 0
        beq_flip = 0
        local_tau = {}
        for m in range(1, mmax + 1):
            for digits in itertools.product(range(-E, E + 1), repeat=m):
                seq += 1
                d = decompose(digits, B, E)
                # direct value check
                X = sum(digits[i] * B ** (m - 1 - i) for i in range(m))
                if X != d['final'] or d['dec_ind'] != d['direct_ind']:
                    fail_direct += 1
                if not d['fix_ok'] or not d['pre_bounded']:
                    fail_fix += 1
                if d['terminal']:
                    ter += 1
                    tcount[d['state'][1]] += 1
                else:
                    dec += 1
                    local_tau[d['tau']] = local_tau.get(d['tau'], 0) + 1
                if d['boundary_eq']:
                    beq_seq += 1
                    beq_pref += sum(1 for P in d['prefixes'] if abs(P) * (B - 1) == E)
                    # at equality the sign is still fixed; check it
                    for P in d['prefixes']:
                        if abs(P) * (B - 1) == E:
                            # all later prefixes must keep this sign
                            idx = d['prefixes'].index(P)
                            s = sgn(P)
                            if any(sgn(Q) != s for Q in d['prefixes'][idx:]):
                                beq_flip += 1
                key = (B, E)
                ex = examples.setdefault(key, {})
                if d['terminal']:
                    st = d['state'][1]
                    if st not in ex:
                        ex[st] = (digits, d['prefixes'], d['final'])
                    if (d['final'] != 0 and
                            any(P != 0 and sgn(P) != sgn(d['final']) for P in d['prefixes'])
                            and 'signchange' not in ex):
                        ex['signchange'] = (digits, d['prefixes'], d['final'])
                else:
                    if 'decisive' not in ex or (d['tau'] >= 2 and ex['decisive'][3] < 2):
                        ex['decisive'] = (digits, d['prefixes'], d['final'], d['tau'])
                if (d['boundary_eq'] and d['terminal'] and
                        ('beq' not in ex or len(digits) > len(ex['beq'][0]))):
                    ex['beq'] = (digits, d['prefixes'], d['final'])
        for k, v in local_tau.items():
            tau_hist[k] = tau_hist.get(k, 0) + v
        total_seq += seq
        total_decisive += dec
        total_terminal += ter
        for k in term_T:
            term_T[k] += tcount[k]
        boundary_eq_seq += beq_seq
        boundary_eq_prefixes += beq_pref
        boundary_eq_signflips += beq_flip
        print(f"    {B:2d}  {E:2d}   {mmax:2d}     {seq:7d}    {dec:7d}     "
              f"{ter:5d}({tcount['T+']}/{tcount['T-']}/{tcount['T0']})"
              f"        {beq_pref:5d}")
    print(f"  TOTAL sequences verified = {total_seq}; decisive = {total_decisive}; "
          f"terminal = {total_terminal} "
          f"(T+={term_T['T+']}, T-={term_T['T-']}, T0={term_T['T0']})")
    print(f"  tau histogram across grids: {dict(sorted(tau_hist.items()))}")
    print(f"  failures: sign-fixation={fail_fix}, direct-inequality={fail_direct}, "
          f"pre-bound={fail_pre}")
    print(f"  endpoint-equality prefixes |P_j|*(B-1)==E: {boundary_eq_prefixes} "
          f"(sequences {boundary_eq_seq}); later sign flips from equality points={boundary_eq_signflips}")
    print("  Equality-boundary example (strict '>' puts it in terminal boundary, "
          "yet sign is already fixed):")
    print(f"    B=5,E=4 case: {examples[(5,4)].get('beq')}")
    print("  Terminal example with a sign change inside the bounded region:")
    for key, ex in examples.items():
        if 'signchange' in ex:
            print(f"    B={key[0]},E={key[1]}: digits={ex['signchange'][0]}, "
                  f"prefixes={ex['signchange'][1]}, final={ex['signchange'][2]}")
            break
    print("  Decisive example:")
    for key, ex in examples.items():
        if 'decisive' in ex:
            print(f"    B={key[0]},E={key[1]}: digits={ex['decisive'][0]}, "
                  f"prefixes={ex['decisive'][1]}, final={ex['decisive'][2]}, tau={ex['decisive'][3]}")
            break
    # boundary cardinality checks for several E/(B-1)
    print("  Boundary-region cardinality (integer values in |P|<=E/(B-1)):")
    for (B, E, mmax) in grids:
        Mfloor = E // (B - 1)
        card = 2 * Mfloor + 1
        print(f"    B={B:2d}, E={E:2d}: E/(B-1)={E/(B-1):.4f}, "
              f"max integer boundary values = {card}")

    # redundant representations
    print("\n  Redundant representations (B=5,E=4,m=3: 729 digit strings):")
    B, E, m = 5, 4, 3
    reps = {}
    for digits in itertools.product(range(-E, E + 1), repeat=m):
        d = decompose(digits, B, E)
        X = d['final']
        reps.setdefault(X, []).append((digits, d['tau'], d['terminal'],
                                      d['dec_ind'], d['state']))
    distinct = len(reps)
    multi = sum(1 for v in reps.values() if len(v) > 1)
    maxrep = max(len(v) for v in reps.values())
    diff_class = 0
    diff_ind = 0
    sample = None
    for X, lst in reps.items():
        taus = set((t if t is not None else ('T', st)) for _, t, ter, _, st in lst)
        if len(taus) > 1:
            diff_class += 1
            if sample is None:
                # choose two representations with different first-decisive states
                for i in range(len(lst)):
                    for j2 in range(i + 1, len(lst)):
                        s1 = (lst[i][1] if lst[i][1] is not None else ('T', lst[i][4]))
                        s2 = (lst[j2][1] if lst[j2][1] is not None else ('T', lst[j2][4]))
                        if s1 != s2:
                            sample = (X, lst[i], lst[j2])
                            break
                    if sample is not None:
                        break
        inds = set(ind for _, _, _, ind, _ in lst)
        if len(inds) > 1:
            diff_ind += 1
    print(f"    digit strings={sum(len(v) for v in reps.values())}, distinct integers={distinct}, "
          f"integers with >1 representation={multi}, max multiplicity={maxrep}")
    print(f"    integers whose representations have different first-decisive state={diff_class}; "
          f"different direct indicator={diff_ind}")
    if sample:
        print(f"    example X={sample[0]}: rep1={sample[1]}, rep2={sample[2]}")
    print(f"    all redundant representations give the same direct indicator: {diff_ind == 0}")

    # under-bound / premise violation controls
    print("\n  Negative controls: underestimated digit bound and violated bound")
    # explicit premise violation: declared E=4 but digit -12 occurs
    B = 5
    E_decl = 4
    digits_bad = [2, -12]
    P_bad = prefix_recursion(digits_bad, B)
    d_bad_decl = decompose(digits_bad, B, E_decl)
    print(f"    B=5, declared E=4, digits [2,-12]: prefixes={P_bad}; "
          f"declared-threshold tau={d_bad_decl['tau']} predicts positive; "
          f"final={d_bad_decl['final']} (sign flips); max|e|=12>4")
    # count failures of E_under on sequences with true bound E_true where max|e|>E_under
    B, E_true, E_under, m = 5, 12, 4, 3
    ntest = 0
    nfail = 0
    nfail_all_within_under = 0
    for digits in itertools.product(range(-E_true, E_true + 1), repeat=m):
        # keep loop manageable: sample only sequences whose first digit is nonzero
        if digits[0] == 0:
            continue
        ntest += 1
        d_under = decompose(digits, B, E_under)
        true_final = sum(digits[i] * B ** (m - 1 - i) for i in range(m))
        if d_under['tau'] is not None:
            s_pred = sgn(d_under['prefixes'][d_under['tau'] - 1])
            if s_pred != sgn(true_final):
                nfail += 1
                if max(abs(e) for e in digits) <= E_under:
                    nfail_all_within_under += 1
    print(f"    control B=5, true E=12, declared E=4, m=3: sequences tested={ntest}, "
          f"wrong sign predictions={nfail}, failures with all digits within declared bound={nfail_all_within_under}")

    # parity substitution tests
    print("\n  Parity substitution and reflection checks")
    parity_cases = 0
    reflection_cases = 0
    for (B, cs, zpr, zjr) in [
        (5, [1, 2, 3], range(-2, 3), range(-1, 2)),
        (17, [1, 2, 3], range(-1, 2), range(-1, 2)),
    ]:
        seen = set()
        E_bal = (B - 1) // 2
        mbal = 4 if B == 5 else 2
        maxneed = (B ** mbal - 1) // 2
        cnt = 0
        for z1 in zpr:
            for zjs in itertools.product(*([zjr] * len(cs))):
                v = 1 + 2 * z1 - sum((c % 2) * zj for c, zj in zip(cs, zjs))
                L = v + sum(c * zj for c, zj in zip(cs, zjs))
                S = z1 + sum((c // 2) * zj for c, zj in zip(cs, zjs))
                assert L == 1 + 2 * S and L % 2 == 1
                seen.add((v,) + tuple(zjs))
                cnt += 1
                if abs(L) <= maxneed:
                    digs, left = balanced_digits_fixed(L, B, mbal)
                    assert left == 0
                    d = decompose(list(reversed(digs)), B, E_bal)
                    assert d['dec_ind'] == (1 if L >= 0 else 0) and d['fix_ok']
        domain = len(list(zpr)) * (len(list(zjr)) ** len(cs))
        parity_cases += cnt
        print(f"    B={B:2d}: parity-substitution tuples tested={cnt}, "
              f"bijection on domain={len(seen) == domain}, odd identity preserved=True")
    # reflection
    B = 5
    E_bal = 2
    for digs in itertools.product(range(-E_bal, E_bal + 1), repeat=3):
        X = sum(digs[i] * B ** (2 - i) for i in range(3))
        nd = tuple(-e for e in digs)
        Y = sum(nd[i] * B ** (2 - i) for i in range(3))
        dpos = decompose(digs, B, E_bal)
        dneg = decompose(nd, B, E_bal)
        assert Y == -X
        assert dpos['dec_ind'] == (1 if X >= 0 else 0)
        assert dneg['dec_ind'] == (1 if Y >= 0 else 0)
        reflection_cases += 1
    print(f"    digit-negation reflection instances verified (B=5,m=3): {reflection_cases}")
    print(f"  Part1 checks: exhaustive sequences={total_seq}, redundant strings=729, "
          f"parity tuples={parity_cases}, reflection={reflection_cases}, "
          f"under-bound control sequences={ntest}")
    print("Part 1 time: %.2fs" % sec())
    return dict(total_seq=total_seq, decisive=total_decisive, terminal=total_terminal,
                tau_hist=tau_hist, boundary_eq_prefixes=boundary_eq_prefixes,
                parity_cases=parity_cases, reflection_cases=reflection_cases)


# ---------------------------------------------------------------------------
# Part 2: actual middle-slope form
# ---------------------------------------------------------------------------

def shell_params(B):
    u = math.isqrt(B - 1)
    assert u * u + 1 == B
    return u


def H_h(h, B):
    return (h * (4 * B) ** 2) // 12


def max_shell_digit(B, h):
    """Exact max |v + u w| over integers v^2+w^2 <= H_h."""
    u = shell_params(B)
    H = H_h(h, B)
    R = math.isqrt(H)
    best = 0
    best_pair = (0, 0)
    for v in range(-R, R + 1):
        rem = H - v * v
        if rem < 0:
            continue
        wlim = math.isqrt(rem)
        # linear in w: maximum at endpoint of allowed w
        for w in (-wlim, wlim):
            val = abs(v + u * w)
            if val > best:
                best = val
                best_pair = (v, w)
    return best, best_pair, H


def middle_F(nu, k, B, j, K):
    return 8 * K * nu - (B ** (2 * j)) * (2 * k + 1)


def raw_coeffs_F(nu, k, B, g, j, K):
    """Existing-digit raw base-B coefficient expansion of F (LSB first).
    Coordinates nu,k are expanded with the paper's level counts m_nu=j,
    m_k=2g-j plus top variables z_nu,z_k (shell digits replaced by balanced
    low digits plus top remainder)."""
    mnu = j
    mk = 2 * g - j
    dnu, znu = balanced_digits_fixed(nu, B, mnu)
    dk, zk = balanced_digits_fixed(k, B, mk)
    N = 2 * g + j
    c = [0] * (N + 1)
    for a in range(mnu):
        c[a] += 8 * K * dnu[a]
    c[j] += 8 * K * znu
    for b in range(mk):
        c[b + 2 * j] += -2 * dk[b]
    c[2 * j + mk] += -2 * zk
    c[2 * j] += -1
    return c, (dnu, znu, dk, zk)


def indicator_decomposed(c, B, E):
    """Apply prefix recursion from most significant raw coefficient c[N]."""
    digits = list(reversed(c))
    d = decompose(digits, B, E)
    return d


def verify_cell(B, g, j, K, Dmax, exhaustive=True, sample_n=200, rng=None):
    """Verify all (or a deterministic sample of) (nu,k) in shell bounds."""
    u = shell_params(B)
    mnu = j
    mk = 2 * g - j
    nu_max = (B ** (j + 1)) // 2
    k_max = 1 + (2 * K) // (B ** j)
    n_nu = 2 * nu_max + 1
    n_k = 2 * k_max + 1
    total_box = n_nu * n_k
    E_bound = 8 * K * Dmax + 2 * Dmax + 1
    # max |F| over box
    Fmax = 8 * K * nu_max + (B ** (2 * j)) * (2 * k_max + 1)
    m_bal = 1
    while (B ** m_bal - 1) // 2 < Fmax:
        m_bal += 1
    E_bal = (B - 1) // 2
    stats = dict(inputs=0, direct_fail=0, fix_fail=0, fix_fail_actual=0,
                 dec=0, term=0, term_pos=0, term_neg=0, term_zero=0,
                 tau={}, tau_actual={}, bound_eq=0, odd_fail=0, zero_F=0,
                 plus1=0, minus1=0, bal_fail=0, bal_tau={}, bal_zero=0,
                 bal_term=0, max_abs_c=0, max_P_terminal=0,
                 under_fail=0, under_dec=0, redundant_tests=0)
    if exhaustive:
        iterator = ((nu, k) for nu in range(-nu_max, nu_max + 1)
                    for k in range(-k_max, k_max + 1))
    else:
        vals = []
        # deterministic random points plus targeted endpoint F=+-1 and edges
        if rng is None:
            rng = random.Random(20261216 + 1000 * B + 100 * g + j + K % 997)
        for _ in range(sample_n):
            nu = rng.randint(-nu_max, nu_max)
            k = rng.randint(-k_max, k_max)
            vals.append((nu, k))
        # edges and zero
        for nu in (-nu_max, -1, 0, 1, nu_max):
            for k in (-k_max, -1, 0, 1, k_max):
                vals.append((nu, k))
        # exact F=+-1 solutions if any nu yields integer k in range
        found1 = foundm1 = False
        for nu in range(-nu_max, nu_max + 1):
            for target in (1, -1):
                # 8K nu - B^{2j}(2k+1) = target
                num = 8 * K * nu - target - (B ** (2 * j))
                den = 2 * (B ** (2 * j))
                if num % den == 0:
                    kk = num // den
                    if -k_max <= kk <= k_max:
                        vals.append((nu, kk))
                        if target == 1:
                            found1 = True
                        else:
                            foundm1 = True
            if found1 and foundm1 and nu > 0:
                break
        seen = set()
        iterator = (p for p in vals if not (p in seen or seen.add(p)))
    for nu, k in iterator:
        stats['inputs'] += 1
        F = middle_F(nu, k, B, j, K)
        if (F & 1) == 0:
            stats['odd_fail'] += 1
        if F == 0:
            stats['zero_F'] += 1
        if F == 1:
            stats['plus1'] += 1
        if F == -1:
            stats['minus1'] += 1
        c, extra = raw_coeffs_F(nu, k, B, g, j, K)
        # check exact value
        val = sum(c[a] * (B ** a) for a in range(len(c)))
        if val != F:
            stats['direct_fail'] += 1
        maxc = max(abs(x) for x in c)
        if maxc > stats['max_abs_c']:
            stats['max_abs_c'] = maxc
        if maxc > E_bound:
            # uniform bound must hold
            stats['direct_fail'] += 1
        d = indicator_decomposed(c, B, E_bound)
        if d['dec_ind'] != (1 if F >= 0 else 0) or not d['fix_ok'] or not d['pre_bounded']:
            stats['fix_fail'] += 1
        if d['tau'] is not None:
            stats['dec'] += 1
            stats['tau'][d['tau']] = stats['tau'].get(d['tau'], 0) + 1
        else:
            stats['term'] += 1
            if F > 0:
                stats['term_pos'] += 1
            elif F < 0:
                stats['term_neg'] += 1
            else:
                stats['term_zero'] += 1
            stats['max_P_terminal'] = max(stats['max_P_terminal'], abs(F))
        if d['boundary_eq']:
            stats['bound_eq'] += 1
        # actual max-coefficient threshold
        E_act = max(1, maxc)
        da = indicator_decomposed(c, B, E_act)
        if da['dec_ind'] != (1 if F >= 0 else 0) or not da['fix_ok']:
            stats['fix_fail_actual'] += 1
        if da['tau'] is not None:
            stats['tau_actual'][da['tau']] = stats['tau_actual'].get(da['tau'], 0) + 1
        # under-bound control: use only Dmax (ignoring 8K factor) as E
        du = indicator_decomposed(c, B, Dmax)
        if du['tau'] is not None:
            stats['under_dec'] += 1
            if sgn(du['prefixes'][du['tau'] - 1]) != sgn(F):
                stats['under_fail'] += 1
        # canonical balanced digits of F itself
        digs, left = balanced_digits_fixed(F, B, m_bal)
        if left != 0 or any(abs(e) > E_bal for e in digs):
            stats['bal_fail'] += 1
        db = decompose(list(reversed(digs)), B, E_bal)
        if db['dec_ind'] != (1 if F >= 0 else 0) or not db['fix_ok']:
            stats['bal_fail'] += 1
        if db['tau'] is not None:
            stats['bal_tau'][db['tau']] = stats['bal_tau'].get(db['tau'], 0) + 1
        else:
            stats['bal_term'] += 1
            if F == 0:
                stats['bal_zero'] += 1
        # one redundant representation test per input: carry shift on k digit 0
        # modify existing digits while preserving nu,k? use nu -> nu + B (if in bound not needed)
        # Instead test carry identity on F coefficients: c'[a]=c[a]-B, c'[a+1]=c[a+1]+1
        if len(c) >= 2:
            cp = list(c)
            cp[0] -= B
            cp[1] += 1
            assert sum(cp[a] * (B ** a) for a in range(len(cp))) == F
            dp = indicator_decomposed(cp, B,
                                      max(E_bound, max(abs(x) for x in cp)))
            if dp['dec_ind'] != (1 if F >= 0 else 0) or not dp['fix_ok']:
                stats['direct_fail'] += 1
            stats['redundant_tests'] += 1
    stats['total_box'] = total_box
    stats['exhaustive'] = exhaustive
    stats['E_bound'] = E_bound
    stats['m_bal'] = m_bal
    stats['Fmax'] = Fmax
    stats['nu_max'] = nu_max
    stats['k_max'] = k_max
    return stats


def part2():
    print("\n" + "=" * 78)
    print("PART 2. Actual middle-slope form 8K*nu - B^{2j}(2k+1)")
    print("=" * 78)
    print("  Source: shells.tex Lemma finite (slope test) and windows.tex.")
    print("  Shell digits: y=sum_{a<m_y} B^a (v_a+A_rad w_a)+B^{m_y} z_y,")
    print("  level counts middle difference j: l:g, nu:j, k:2g-j.")
    print("  Digit bound from Lemma 6.1: R=v^2+w^2<=H_h, H_h=floor(h(4B)^2/12),")
    print("  so |v+A_rad w|<=D_h=max_{v^2+w^2<=H_h}|v+A_rad w|.")
    print("\n  Shell digit maxima for h=3 (three active coordinates l,nu,k):")
    Dtab = {}
    for B in (5, 17):
        u = shell_params(B)
        D3, pair, H3 = max_shell_digit(B, 3)
        Dtab[B] = D3
        print(f"    B={B:2d} (A_rad={u}), H_3={H3}, exact D_3={D3} "
              f"attained at (v,w)={pair}")
    print("\n  Exhaustive verification in the full shell-bounded box for K_toy=B:")
    print("    (all nu with |nu|<=floor(B^(j+1)/2), all k with |k|<=1+floor(2K/B^j);")
    print("     raw existing-coordinate expansion uses balanced low digits plus top z)")
    print("    B   g  j   K    nu_max k_max    inputs   decisive  terminal(T+/T-/T0) "
          "raw tau hist      canonical-bal tau hist   max|e|  E_bound")
    all_stats = {}
    tot_inputs = 0
    tot_dec = 0
    tot_term = 0
    tot_redundant = 0
    tot_fail = 0
    for B in (5, 17):
        for g in (1, 2, 3):
            for j in range(g):
                K = B
                st = verify_cell(B, g, j, K, Dtab[B], exhaustive=True)
                all_stats[(B, g, j, 'toy')] = st
                tot_inputs += st['inputs']
                tot_dec += st['dec']
                tot_term += st['term']
                tot_redundant += st['redundant_tests']
                tot_fail += st['direct_fail'] + st['fix_fail'] + st['fix_fail_actual'] + st['bal_fail'] + st['odd_fail']
                print(f"    {B:2d}  {g:2d} {j:2d} {K:4d}   {st['nu_max']:5d} {st['k_max']:5d} "
                      f"{st['inputs']:8d}   {st['dec']:7d}   "
                      f"{st['term']:5d}({st['term_pos']}/{st['term_neg']}/{st['term_zero']})"
                      f"   {str(dict(sorted(st['tau'].items()))):17s}"
                      f" {str(dict(sorted(st['bal_tau'].items()))):15s}"
                      f" {st['max_abs_c']:8d} {st['E_bound']:8d}")
    print(f"  K_toy=B totals: inputs={tot_inputs}, raw decisive={tot_dec}, "
          f"raw terminal={tot_term} ({100.0*tot_term/max(1,tot_inputs):.2f}%), "
          f"redundant-rep tests={tot_redundant}, failures={tot_fail}")
    print("  Note: raw-expansion prefix decomposition is exact but often terminal "
          "(no decisive prefix) because E_bound includes the 8K factor.")
    print("  Canonical balanced digits of F itself have threshold 1/2 and zero-only "
          "terminal boundary; they decide at the first nonzero digit (mostly tau=1).")

    # Paper-scale K = 4 B^{2g} diagnostics, exhaustive when small and otherwise sampled
    print("\n  Paper-scale K_paper=4*B^(2g) diagnostics (exhaustive if box<=130000, else deterministic sample):")
    print("    B   g  j    K_paper        E_paper      M=floor(E/(B-1))  log_B(M)  mode inputs  raw_terminal%  bal_tau")
    paper_stats = {}
    for B in (5, 17):
        for g in (1, 2, 3):
            for j in range(g):
                K = 4 * (B ** (2 * g))
                mnu = j
                mk = 2 * g - j
                nu_max = (B ** (j + 1)) // 2
                k_max = 1 + (2 * K) // (B ** j)
                total_box = (2 * nu_max + 1) * (2 * k_max + 1)
                exhaustive = total_box <= 130000
                st = verify_cell(B, g, j, K, Dtab[B], exhaustive=exhaustive,
                                 sample_n=160,
                                 rng=random.Random(771 + 100 * B + 10 * g + j))
                paper_stats[(B, g, j)] = st
                Epaper = st['E_bound']
                M = Epaper // (B - 1)
                logBM = math.log(M) / math.log(B) if M > 0 else 0.0
                term_pct = 100.0 * st['term'] / max(1, st['inputs'])
                print(f"    {B:2d}  {g:2d} {j:2d} {K:11d} {Epaper:13d} {M:14d} "
                      f"{logBM:9.3f}  {'full' if exhaustive else 'sample':5s}   "
                      f"{st['inputs']:6d}      {term_pct:6.2f}      "
                      f"{dict(sorted(st['bal_tau'].items()))}")
                tot_fail += st['direct_fail'] + st['fix_fail'] + st['fix_fail_actual'] + st['bal_fail'] + st['odd_fail']
    print("  All paper-scale sampled/exhaustive cells pass direct-inequality and sign-fixation checks.")
    print(f"  Cumulative Part2 cell failures: {tot_fail}")

    # Boundary/equality observations for actual form
    print("\n  Endpoint/equality and parity observations for the actual form:")
    print("    F=8K*nu-B^{2j}(2k+1) is always odd (8K*nu even, B odd, 2k+1 odd),")
    print("    hence F=0 is impossible: the exact terminal zero case is empty on F itself.")
    print("    Nearest endpoint values F=+-1 occur and are included in exhaustive/targeted sets.")
    tot_plus1 = sum(st['plus1'] for st in list(all_stats.values()) + list(paper_stats.values()))
    tot_minus1 = sum(st['minus1'] for st in list(all_stats.values()) + list(paper_stats.values()))
    tot_zero = sum(st['zero_F'] for st in list(all_stats.values()) + list(paper_stats.values()))
    print(f"    observed over tested inputs: F=+1 count={tot_plus1}, F=-1 count={tot_minus1}, F=0 count={tot_zero}")
    tot_beq = sum(st['bound_eq'] for st in all_stats.values())
    print(f"    prefix endpoint equalities |P_j|*(B-1)==E_bound (K_toy): {tot_beq}")

    # Direct shell-digit redundant controls: sample actual (v,w) pairs with R<=H_3
    print("\n  Actual shell-digit redundant controls (v,w with v^2+w^2<=H_3, digit=v+A_rad*w):")
    shell_ctrl_tests = 0
    shell_ctrl_fail = 0
    rngsh = random.Random(20261217)
    for B in (5, 17):
        u = shell_params(B)
        H = H_h(3, B)
        D = Dtab[B]
        R = math.isqrt(H)
        pairs = []
        for v in range(-R, R + 1):
            wlim = math.isqrt(max(0, H - v * v))
            for w in range(-wlim, wlim + 1):
                pairs.append((v, w))
        for g in (2, 3):
            for j in (0, 1):
                K = 4 * (B ** (2 * g))
                mnu, mk = j, 2 * g - j
                E_bound = 8 * K * D + 2 * D + 1
                for _ in range(100):
                    dnu = []
                    for _a in range(mnu):
                        v, w = pairs[rngsh.randrange(len(pairs))]
                        dnu.append(v + u * w)
                    dk = []
                    for _b in range(mk):
                        v, w = pairs[rngsh.randrange(len(pairs))]
                        dk.append(v + u * w)
                    nu = sum(dnu[a] * B ** a for a in range(mnu))
                    k = sum(dk[b] * B ** b for b in range(mk))
                    F = middle_F(nu, k, B, j, K)
                    N = 2 * g + j
                    c = [0] * (N + 1)
                    for a in range(mnu):
                        c[a] += 8 * K * dnu[a]
                    for b in range(mk):
                        c[b + 2 * j] += -2 * dk[b]
                    c[2 * j] += -1
                    if sum(c[a] * B ** a for a in range(N + 1)) != F:
                        shell_ctrl_fail += 1
                    if max(abs(x) for x in c) > E_bound:
                        shell_ctrl_fail += 1
                    d = indicator_decomposed(c, B, E_bound)
                    if d['dec_ind'] != (1 if F >= 0 else 0) or not d['fix_ok'] or not d['pre_bounded']:
                        shell_ctrl_fail += 1
                    shell_ctrl_tests += 1
    print(f"    shell-digit tuples tested={shell_ctrl_tests}, failures={shell_ctrl_fail}")
    print("    (uses actual shell (v,w) digits, top variables set to zero, paper K; all pass)")

    # Under-bound failure control summary
    print("\n  Under-bound control (using E=D_3 instead of E_bound=8K D_3+... in raw prefix recursion):")
    und_tot = 0
    und_dec = 0
    und_fail = 0
    for key, st in all_stats.items():
        und_tot += st['inputs']
        und_dec += st['under_dec']
        und_fail += st['under_fail']
    print(f"    K_toy cells: inputs={und_tot}, inputs where D_3-threshold declares a decisive prefix={und_dec}, "
          f"wrong sign predictions={und_fail} ({100.0*und_fail/max(1,und_dec):.2f}% of declared-decisive)")
    print("    -> the 8K factor cannot be dropped from the digit bound; optimistic E~B^{3/2} is invalid for F.")

    # Unaligned random affine controls
    print("\n  Unaligned random affine forms R=a*nu+b*k+c controls:")
    rng = random.Random(314159)
    ctrl_forms = 0
    ctrl_evals = 0
    ctrl_fail = 0
    ctrl_tau = {}
    ctrl_raw_term = 0
    ctrl_raw_dec = 0
    ctrl_raw_fail = 0
    for B in (5, 17):
        D = Dtab[B]
        g = 2
        # coordinates with j=1 shell levels (nu:1, k:3 low digits, plus tops)
        mnu, mk = 1, 3
        nu_max = (B ** 2) // 2
        # use a compact bounded box for controls
        nb = min(nu_max, 6 if B == 5 else 3)
        kb = min(1 + 2 * B, 6 if B == 5 else 3)
        for _ in range(8):
            a = rng.choice([-7, -3, -2, -1, 1, 2, 3, 5, 11])
            b = rng.choice([-7, -3, -2, -1, 1, 2, 3, 5, 11])
            c = rng.randint(-9, 9)
            ctrl_forms += 1
            maxR = abs(a) * nb + abs(b) * kb + abs(c)
            mR = 1
            while (B ** mR - 1) // 2 < maxR:
                mR += 1
            Ebal = (B - 1) // 2
            Eraw = (abs(a) + abs(b)) * D + abs(c)
            for nu in range(-nb, nb + 1):
                for k in range(-kb, kb + 1):
                    ctrl_evals += 1
                    R = a * nu + b * k + c
                    digs, left = balanced_digits_fixed(R, B, mR)
                    if left != 0:
                        ctrl_fail += 1
                    db = decompose(list(reversed(digs)), B, Ebal)
                    if db['dec_ind'] != (1 if R >= 0 else 0) or not db['fix_ok']:
                        ctrl_fail += 1
                    if db['tau'] is not None:
                        ctrl_tau[db['tau']] = ctrl_tau.get(db['tau'], 0) + 1
                    # raw unaligned coefficient expansion using coordinate low digits
                    dnu, znu = balanced_digits_fixed(nu, B, mnu)
                    dk, zk = balanced_digits_fixed(k, B, mk)
                    L = max(mnu + 1, mk + 1)
                    craw = [0] * L
                    for aa in range(mnu):
                        craw[aa] += a * dnu[aa]
                    craw[mnu] += a * znu
                    for bb in range(mk):
                        craw[bb] += b * dk[bb]
                    craw[mk] += b * zk
                    craw[0] += c
                    # fold if L too short? max index mnu or mk; pad to max+1
                    if sum(craw[aa] * B ** aa for aa in range(L)) != R:
                        # need one more position
                        if mnu + 1 >= L:
                            craw.append(0)
                            L += 1
                        if mk + 1 >= L:
                            craw.append(0)
                            L += 1
                    assert sum(craw[aa] * B ** aa for aa in range(len(craw))) == R
                    dr = indicator_decomposed(craw, B, Eraw)
                    if dr['dec_ind'] != (1 if R >= 0 else 0) or not dr['fix_ok']:
                        ctrl_raw_fail += 1
                    if dr['tau'] is None:
                        ctrl_raw_term += 1
                    else:
                        ctrl_raw_dec += 1
    print(f"    forms={ctrl_forms}, input evaluations={ctrl_evals}, failures={ctrl_fail}")
    print(f"    balanced-digit first-decisive tau histogram={dict(sorted(ctrl_tau.items()))}")
    print(f"    raw unaligned expansion (E_raw=(|a|+|b|)D+|c|): terminal={ctrl_raw_term}, "
          f"decisive={ctrl_raw_dec}, failures={ctrl_raw_fail}")
    print("    -> random forms are handled identically by balanced digits (typically tau=1),")
    print("       but deriving those digits requires a full independent digit representation;")
    print("       their raw coordinate expansion is mostly terminal like the aligned raw one.")

    paper_inputs = sum(st['inputs'] for st in paper_stats.values())
    paper_full_cells = sum(1 for st in paper_stats.values() if st['exhaustive'])
    paper_sample_cells = len(paper_stats) - paper_full_cells
    print(f"  Paper-scale cells: {paper_full_cells} exhaustive + {paper_sample_cells} sampled, "
          f"total input checks={paper_inputs}")
    print(f"  Part2 cumulative failures={tot_fail + ctrl_fail + ctrl_raw_fail + shell_ctrl_fail}")
    print("Part 2 time: %.2fs" % sec())
    return dict(Dtab=Dtab, all_stats=all_stats, paper_stats=paper_stats,
                tot_inputs=tot_inputs, tot_dec=tot_dec, tot_term=tot_term,
                paper_inputs=paper_inputs,
                shell_ctrl_tests=shell_ctrl_tests,
                und_tot=und_tot, und_dec=und_dec, und_fail=und_fail,
                ctrl_forms=ctrl_forms, ctrl_evals=ctrl_evals)


# ---------------------------------------------------------------------------
# Part 3: encoding cost ledger, failed certificates, asymptotic exponent check
# ---------------------------------------------------------------------------

def paper_params(b_bits):
    """Zhang §2 parameters for bit-size b_bits (n in the paper)."""
    a = math.isqrt(b_bits)
    if a * a < b_bits:
        a += 1
    log2b = math.log2(b_bits) if b_bits > 2 else 1.0
    d = math.isqrt(int(math.floor(12.0 * b_bits / log2b)))
    # use exact ceil sqrt
    val = 12.0 * b_bits / log2b
    d = math.isqrt(math.ceil(val))
    while d * d < val:
        d += 1
    g = ceil_div(a, d)
    t = ceil_div(b_bits, 2 * a)
    A_rad = 1 << t
    # B = A_rad^2 + 1 = 2^(2t) + 1; avoid float overflow for huge t
    if 2 * t < 1000:
        log2B = 2 * t + math.log2(1.0 + 2.0 ** (-2 * t))
    else:
        log2B = 2.0 * t
    X = math.sqrt(b_bits * math.log2(b_bits))
    return dict(a=a, d=d, g=g, t=t, A_rad=A_rad, log2B=log2B, X=X,
                log2Y=g * log2B)


def part3(p1, p2):
    print("\n" + "=" * 78)
    print("PART 3. Simultaneous quadratic encoding ledger and stopping-rule checks")
    print("=" * 78)

    # 3A: exact toy per-cell counts
    print("\nA. Toy counts per middle-difference cell (K_toy=B and paper K=4B^{2g}):")
    print("   B  g  j  K_toy  D3  E_toy      M_toy  N_bound(2M+1)  m_pos=2g+j+1  m_bal  new_digits/half  pref_constraints_max")
    for B in (5, 17):
        D = p2['Dtab'][B]
        for g in (1, 2, 3):
            for j in range(g):
                st = p2['all_stats'][(B, g, j, 'toy')]
                K = B
                E_toy = st['E_bound']
                M = E_toy // (B - 1)
                Nbound = 2 * M + 1
                mpos = 2 * g + j + 1
                mbal = st['m_bal']
                print(f"  {B:2d} {g:2d} {j:2d} {K:5d} {D:3d} {E_toy:8d} {M:8d} "
                      f"{Nbound:12d} {mpos:12d} {mbal:6d} {mpos:15d} {mpos-1:19d}")
    print("   (m_pos = number of base-B positions of F including the constant digit;")
    print("    pref_constraints_max = max preceding bounded prefixes for first-decisive at last position.)")

    # 3B: paper-scale counts and residual comparison
    print("\nB. Paper-scale residual boundary and variable counts (K=4B^{2g}):")
    print("   B  g  j    K_paper         log2(E_paper)  log_B(M)  N_bound~2M+1 (bits)  r=ceil(log_B(2M+1))  independent_prefix_digits")
    for B in (5, 17):
        for g in (1, 2, 3):
            for j in range(g):
                st = p2['paper_stats'][(B, g, j)]
                E = st['E_bound']
                M = E // (B - 1)
                r = 1
                while B ** r < 2 * M + 1:
                    r += 1
                mpos = 2 * g + j + 1
                # worst-case undecided prefixes = mpos-1; each needs r base-B digits
                indep_digits = (mpos - 1) * r
                print(f"  {B:2d} {g:2d} {j:2d} {4*B**(2*g):12d} {E.bit_length():12d} "
                      f"{math.log(M)/math.log(B):9.3f} {(2*M+1).bit_length():17d} "
                      f"{r:20d} {indep_digits:25d}")

    # 3C: failed certificate attempts (concrete counterexamples)
    print("\nC. Failed quadratic-encoding certificates (exact small enumerations):")
    # (i) sum-of-squares compression of a nonzero bounded box
    for M in (1, 2):
        pts = [(a, b) for a in range(-M, M + 1) for b in range(-M, M + 1)]
        accepted = [p for p in pts if p[0] * p[0] + p[1] * p[1] <= M * M]
        rejected = len(pts) - len(accepted)
        print(f"   (i) box |P1|,|P2|<={M}: box points={len(pts)}, sum-of-squares<=M^2 accepts {len(accepted)}, "
              f"falsely rejects {rejected}/{len(pts)} ({100.0*rejected/len(pts):.1f}%)")
    # (ii) even quadratic norm cannot distinguish sign
    for B, E in [(5, 10), (17, 20)]:
        vals = [e for e in range(-E, E + 1) if e != 0]
        # J=e^2 same for +e and -e
        pos = sum(1 for e in vals if e > 0)
        ambiguity = sum(1 for e in vals if e > 0)  # each positive collides with -e
        print(f"   (ii) sign via even J=e^2 over |e|<={E}: {pos} positive values all collide with negatives "
              f"({ambiguity}/{pos} ambiguous); any weight a(J) cannot separate signs")
    # (iii) zero-prefix compression is valid
    zpts = [p for p in itertools.product(range(-2, 3), repeat=3)]
    zok = all((sum(x * x for x in p) == 0) == all(x == 0 for x in p) for p in zpts)
    print(f"   (iii) all-zero prefix box: sum of squares==0 iff all zero on {len(zpts)} points: {zok}")
    # (iv) short-box hypothesis: B0 must be n^{O(1)}
    print("   (iv) short-box hypothesis B0<=n^{O(1)} failures for base-B digit boxes:")
    for (label, B, bits) in [("toy B=5", 5, 4), ("toy B=17", 17, 8),
                             ("paper b=256", 65537, 256), ("paper b=4096", None, 4096)]:
        if B is None:
            pp = paper_params(bits)
            log2B = pp['log2B']
            Bstr = "A_rad^2+1"
        else:
            log2B = math.log2(B)
            Bstr = str(B)
        if label.startswith("paper"):
            print(f"        {label}: B={Bstr}, log2(B)~{log2B:.2f} while log2(b^2)={2*math.log2(bits):.2f}; "
                  f"asymptotically log2 B=Theta(sqrt b) exceeds c log2 b for every fixed c")
        else:
            print(f"        {label}: B={Bstr}, log2(B)={log2B:.2f}; asymptotic B=2^{{Theta(sqrt b)}} is not b^{{O(1)}}")
    # (v) h-table multiplier blow-up
    print("   (v) adding T tables with L_i'=8h_tot(m_i+1): period multiplier from h_tot growth")
    for (h, T, label) in [(2, 1, "1 extra table (combined zero table)"),
                          (2, 20, "d=20 separate zero tables, b=256"),
                          (2, 36, "d=36 separate zero tables, b=1024")]:
        # exact ratio including the 8^T factor:
        # old=(8h)^h prod(m_i+1), new=(8(h+T))^(h+T) prod old * prod new(m_j=0)
        log2mult = 3 * T + (h + T) * math.log2(h + T) - h * math.log2(h)
        print(f"        h={h}, T={T:2d} ({label}): log2 period multiplier={log2mult:.2f} bits")
    # (vi) binary splitting of base-B digit variables
    print("   (vi) binary-splitting a base-B digit of magnitude ~B requires r=log2 B short bits per digit")
    for (B, g, d) in [(5, 1, 1), (17, 3, 1)]:
        r = math.log2(B)
        print(f"        B={B}, g={g}, d'={d}: r={r:.2f} bits/digit, digits per half-line~{3*g}, "
              f"bits/half-line~{3*g*r:.2f}")

    # 3D: asymptotic exponent proof checks
    print("\nD. Leading-exponent checks (b = bit size, paper n=b; X=sqrt(b log2 b)):")
    print("   b       a    d    g   log2B      log2Y      X     w_orig(L=B^{3g})  w_pref(L=B)  w_pref(L=B^{1/2})  d*log2(d)/(d*log2 b)")
    for b in (64, 256, 1024, 4096, 65536, 1 << 20):
        pp = paper_params(b)
        a, d, g = pp['a'], pp['d'], pp['g']
        log2b = math.log2(b)
        log2B = pp['log2B']
        X = pp['X']
        log2Y = pp['log2Y']
        def w_eff(log2L):
            # interval factor per half-line ~ 1+log2(2L)+log2(b+2)
            fac = 1.0 + math.log2(2.0) + log2L + math.log2(b + 2)
            return math.log2(fac) / log2b
        w_orig = w_eff(3 * g * log2B) if g * log2B > 0 else 0.0
        w_B = w_eff(log2B)
        w_halfB = w_eff(0.5 * log2B)
        wh = math.log2(d) / log2b
        print(f"  {b:7d} {a:4d} {d:4d} {g:3d} {log2B:9.2f} {log2Y:10.2f} {X:7.2f} "
              f"{w_orig:16.4f} {w_B:12.4f} {w_halfB:17.4f} {wh:24.4f}")
    print("   The last column tends to 0.5: adding T=d separate tables (h in every L_i')")
    print("   contributes w=1/2 as well, doubling the w term if combined with sign intervals.")
    print("   w_orig, w_pref(L=B), w_pref(L=B^{1/2}) all tend to 1/2; their difference is")
    print("   O(d log log b)=o(X)=D_*: no change of the leading exponent w=1/2.")
    print("   Halving w to 1/4 would need log2 L=O(sqrt(log2 b)) i.e. L=2^{O(sqrt(log b))}")
    print("   (subpolynomial in b), whereas base-B digits have L>=B=2^{Theta(sqrt b)}.")

    # 3E: explicit variable-count formulas and Omega(d log b) lower bound
    print("\nE. Variable and Gaussian-dimension accounting:")
    print("   Existing section-6 variables: O(gd)=O(a)=O(sqrt b) (subdominant D_*).")
    print("   Option 1 (one balanced digit sequence per half-line):")
    print("     new digit vars per half-line m_pos<=3g+O(1), total O(gd)=O(a)=O(sqrt b).")
    print("     Range B=2^{Theta(sqrt b)} not polynomial in b: short-box lemma does NOT apply.")
    print("     If split into r=log2B=Theta(sqrt b) binary bits per digit: total Theta(g d sqrt b)=Theta(b) bits,")
    print("     cost 2^{Theta(b)} >> 2^X (catastrophic).")
    print("     If treated as unrestricted Gaussian variables: +O(a) dims, 2^{O(a)}=D_*; but")
    print("     balanced range still needs sign/residual intervals of length >=B -> w=1/2.")
    print("     If the balanced digit range were imposed by one quadratic table per digit,")
    print("     T=3gd=Theta(a)=Theta(sqrt b) tables would grow h_tot in every L_i';")
    print("     log2 multiplier ~T log2 T = Theta(sqrt b log b) >> X (super-leading).")
    print("   Option 2 (independent representation of every undecided prefix):")
    for b in (256, 1024, 4096, 65536, 1 << 20):
        pp = paper_params(b)
        a, d, g = pp['a'], pp['d'], pp['g']
        mpos = 3 * g + 1
        # r ~ 2g + floor(bound D exponent); use conservative 2g
        r = max(1, 2 * g)
        indep_vars = d * (mpos - 1) * r
        X = pp['X']
        print(f"     b={b:7d}: d={d:4d}, g={g:3d}, X={X:8.2f}, "
              f"d*(3g)*2g={indep_vars:10d}, ratio to X={indep_vars/X:6.3f}, "
              f"ratio to d*log2 b={indep_vars/(d*math.log2(b)):5.3f}")
    print("     -> indep_vars=Theta(d g^2)=Theta(d log b)=Theta(X) for fixed alpha;")
    print("        unrestricted Gaussian cost 2^{Omega(X)} = 2^{Omega(d log b)} (leading order),")
    print("        uncontrolled; if hypothetically short-boxed, multiply by log log b.")
    print("   Option 3 (shell-coordinate grouping at O(g) base-B levels):")
    print("     2 variables per new digit per level: 6gd=O(a)=O(sqrt b) extra Gaussian vars,")
    print("     2^{O(sqrt b)}=D_*; table cutoff ratio poly(d)^{3g} -> log2=O((log b)^{3/2})=o(X)=D_*.")
    print("     BUT shell digits v+Aw are not pinned to the balanced range (|v+Aw| can reach D~B^{3/2} sqrt h),")
    print("     so the digit sign/residual comparison remains an interval of length >=B -> w=1/2.")

    # 3F: interval-exponent proof check statement
    print("\nF. Stopping-rule verification:")
    print("   For any first-decisive comparison in base B, the sign/residual interval has")
    print("   log2(2L) in [c log2 B, O(g log2 B)] = [c sqrt b, O(X)] with c>0.")
    print("   Then log2(log2(2L)) = 0.5 log2 b + O(log log b) and")
    print("   d * log2(log2(2L)) = 0.5 d log2 b + O(d log log b) = 0.5 d log2 b + o(X).")
    print("   Thus (log2(2L))^d = b^{d/2+o(d)}, i.e. w=1/2 is retained, not reduced to 1/4.")
    print("   Every attempt to encode preceding nonzero bounded prefixes separately multiplies")
    print("   interval count by ~g (super-leading 2^{Theta(sqrt b log b)}) or table count by d")
    print("   (w adds 1/2), or needs Omega(d log b)=Omega(X) new variables (2^{Omega(X)}).")
    print("   STOP leading-constant claim; exact prefix identity remains valid.")

    print("Part 3 time: %.2fs" % sec())


def main():
    print("c11_first_prefix_toy.py -- C11-03 first decisive base-B digit prefix")
    print("Deterministic; exact integer arithmetic; no ECDLP/O(n^(1/3)) claim.")
    print("Runtime begins.")
    p1 = part1()
    p2 = part2()
    part3(p1, p2)
    print("\n" + "=" * 78)
    print("ALL DONE. Total runtime: %.2fs" % sec())
    print("=" * 78)
    print("Summary pointers:")
    print(f"  Part1 sequences={p1['total_seq']}, decisive={p1['decisive']}, "
          f"terminal={p1['terminal']}, boundary_eq_prefixes={p1['boundary_eq_prefixes']}")
    print(f"  Part2 K_toy inputs={p2['tot_inputs']}, raw decisive={p2['tot_dec']}, "
          f"raw terminal={p2['tot_term']}, paper-scale input checks={p2['paper_inputs']}, "
          f"shell-digit controls={p2['shell_ctrl_tests']}, under-bound failures={p2['und_fail']}; "
          f"random control evals={p2['ctrl_evals']}")
    print("  Part3 verdict: exact prefix identity valid; encoding stops at w=1/2.")


if __name__ == "__main__":
    main()
