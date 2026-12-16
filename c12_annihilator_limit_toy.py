#!/usr/bin/env python3
"""
C12-16: sharp limits on short CM endomorphism annihilators / coefficient heights.

Direction 16 of CODEX_NEXT_IDEAS_12.md.  Baseline: NOTE.md (published
ecdlp-cm-matrix-gate-sqrt6 repository), C12-10, C12-11, C12-12.

Mathematical target (proved algebra in C12_ANNIHILATOR_LIMIT_OPTION.md):
  Let E/F_p be ordinary with End(E)=O a quadratic order, fixed Z-basis
  (1,tau), tau^2 - T tau + D = 0, norm N(A+B tau)=A^2+TAB+DB^2.
  Let P in E(F_p) have order r (prime, or squarefree composite n), r != p.
  (a) If alpha in O\\{0} and alpha(P)=O then n | N(alpha) and N(alpha) >= n
      (group-theoretic kernel: <P> subset ker_red(alpha), n | #ker_red | deg).
  (b) Exactly, alpha(P)=O iff alpha lies in Ann(P), an ideal of O containing
      nO; its index in O is |O.P| in {n, n^2} (for prime r: rO or an index-r
      prime ideal / line a linear congruence mod r).  N(alpha) == 0 mod r is
      necessary but NOT sufficient when Ann(P) is a line and r splits.
  (c) If N(A,B) <= C_tau * max(|A|,|B|)^2 with C_tau = 1+|T|+D, then every
      annihilator endpoint has H=max(|A|,|B|) >= ceil(sqrt(N_min/C_tau));
      for Ann(P)=rO (inert r) H >= r.  For an index-r line, N_min = r*m where
      m >= 1; m=1 iff the prime ideal is principal (fails for nonprincipal
      ideals, e.g. O_-20, r=3, N_min=6).
  (d) Pure I/J signed-step chain: t odd steps d_k, h = max_k(place(d_k)+1)
      quotient factors per term.  Then H <= t (Y-2) Y^{h-1}, so
      t (Y-2) Y^{h-1} >= H_min.  Cancellation can make L1/sum of step norms
      arbitrarily larger than endpoint norm, and can trade t against h.

What the script checks (exact arithmetic, standard library, deterministic):
  1. Basis geometry / Gram inequalities for Eisenstein, Gaussian, two
     non-reduced unimodular bases, and non-maximal orders Z[2i] and Z[sqrt(-5)].
  2. Modular norm forms: split/inert/ramified/conductor counts, r | N and
     r^2 | N for inert primes, exact minimum norms for principal vs
     nonprincipal ideals (O_-20, r=3).
  3. Finite-field CM curves j=0, j=1728, non-maximal O_-16 (j=1/F_13) and
     O_-20 (p=41): point orders, exact enumeration of ALL annihilating (a,b)
     in a box, residue-class structure (rO vs line), minimum norm/height vs
     analytic lower bound, finite-field partition of E[r]\\{O} into eigenspace
     vs generic points, wrong-line N==0 mod r counterexamples.
  4. Signed pure-step chains: canonical base-Y expansions, cancellation chains
     with equal endpoints, equal L1 but different max place/h, norm
     cancellation in nonorthogonal basis, pure-axis vs mixed steps, matrix
     cancellation on P, growing multiples of annihilators, parity refinement.
  5. Place-count bounds for representative Y and step counts t, including the
     exact tradeoff t*(Y-2)*Y^{h-1} >= H_min.
  6. Asymptotic place ledger at n=10^6, 10^100, 10^10000 using the NOTE/C12-12
     parameters: lower bound h1 >= (1/2) log_Y r - O(1) (for tame t), its
     leading exponent (h1/2)L >= (sqrt(6)/2 - o(1)) X_n, and the pure-step
     cost-proxy optimum sqrt(6) at alpha=sqrt(24).

Nothing here is a claim about general algorithms, generic curves, O(n^(1/3)),
practical attacks, or the full Zhang analytic pipeline.  No existing file is
modified.
"""

import math
import sys
import time
from itertools import product

START = time.perf_counter()

# ======================================================================
# Assertion recorder
# ======================================================================

class Rec:
    def __init__(self):
        self.checks = 0
        self.fails = 0
        self.msgs = []

    def check(self, cond, msg=""):
        self.checks += 1
        if not cond:
            self.fails += 1
            if len(self.msgs) < 30:
                self.msgs.append(msg)
        return bool(cond)

R = Rec()


def out(s=""):
    print(s)


# ======================================================================
# Elliptic curve arithmetic over F_p (short Weierstrass)
# ======================================================================

def inv(a, p):
    return pow(a % p, p - 2, p)


def add(P, Q, p, A, B=None):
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


def mul(n, P, p, A, B=None):
    if n < 0:
        return mul(-n, neg(P, p), p, A, B)
    Rq = None
    Q = P
    while n:
        if n & 1:
            Rq = add(Rq, Q, p, A, B)
        Q = add(Q, Q, p, A, B)
        n >>= 1
    return Rq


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


def factor(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def point_order(P, p, A, B, N):
    if P is None:
        return 1
    o = N
    for q in factor(N):
        while o % q == 0 and mul(o // q, P, p, A, B) is None:
            o //= q
    return o


def ceil_sqrt_div(v, C):
    """min H >= 0 with C*H^2 >= v."""
    if v <= 0:
        return 0
    t = (v + C - 1) // C
    h = math.isqrt(t)
    if h * h < t:
        h += 1
    return h


def ceil_log_ge(Y, v):
    """min m >= 0 with Y^m >= v  (NOTE's ceil(log_Y v), v>=1)."""
    if v <= 1:
        return 0
    m = 0
    pw = 1
    while pw < v:
        pw *= Y
        m += 1
    return m


def ceil_log_gt(Y, v):
    """min m >= 1 with Y^m > v  (number of base-Y digit places for v>=1)."""
    m = 1
    pw = Y
    while pw <= v:
        pw *= Y
        m += 1
    return m


# ======================================================================
# Quadratic orders
# ======================================================================

class Order:
    def __init__(self, key, name, T, D, note=""):
        self.key = key
        self.name = name
        self.T = T
        self.D = D
        self.note = note
        self.disc = T * T - 4 * D
        self.C = 1 + abs(T) + D          # max_{|A|,|B|<=1} q(A,B) = 1+|T|+D
        self.lam_max = ((1 + D) + math.sqrt((1 - D) ** 2 + T * T)) / 2.0
        self.lam_min = ((1 + D) - math.sqrt((1 - D) ** 2 + T * T)) / 2.0

    def norm(self, a, b):
        return a * a + self.T * a * b + self.D * b * b

    def form_label(self):
        if self.T == 0:
            return f"A^2+{self.D}B^2"
        return f"A^2+({self.T})AB+{self.D}B^2"


EIS = Order("EIS", "j=0 Eisenstein (1,zeta), zeta^2+zeta+1=0", -1, 1,
            "reduced; angle 120 deg")
GAU = Order("GAU", "j=1728 Gaussian (1,i), i^2+1=0", 0, 1,
            "reduced; orthogonal")
GAU_NR = Order("GAU_NR", "Gaussian non-reduced basis (1,1+i)", 2, 2,
               "unimodular k=1; nonorthogonal")
EIS_NR = Order("EIS_NR", "Eisenstein non-reduced basis (1,2+zeta)", 3, 3,
               "unimodular k=2; lopsided")
O16 = Order("O16", "non-maximal order O_-16 = Z[2i], basis (1,2i)", 0, 4,
            "conductor 2 in Q(i)")
O20 = Order("O20", "order O_-20 = Z[sqrt(-5)], basis (1,sqrt(-5))", 0, 5,
            "class number 2")

ALL_ORDERS = [EIS, GAU, GAU_NR, EIS_NR, O16, O20]

# ======================================================================
# SECTION 1: basis geometry
# ======================================================================

out("=" * 78)
out("C12-16 SHARP ANNIHILATOR LIMIT TOY AUDIT (deterministic, stdlib)")
out("=" * 78)
out()
out("[1] Fixed-basis norm forms, Gram eigenvalues, height constants")
out("    q(A,B) = A^2 + T*A*B + D*B^2 = |A + B*tau|^2;  C_tau = 1+|T|+D")
out("    Gram G=[[1,T/2],[T/2,D]], eigenvalues lam_min, lam_max")
out()
out(f"{'order':<10} {'T':>3} {'D':>3} {'disc':>5} {'C_tau':>5} "
    f"{'lam_min':>8} {'lam_max':>8}  note")
for o in ALL_ORDERS:
    out(f"{o.key:<10} {o.T:>3} {o.D:>3} {o.disc:>5} {o.C:>5} "
        f"{o.lam_min:>8.4f} {o.lam_max:>8.4f}  {o.form_label()} ; {o.note}")
    R.check(o.disc < 0, f"disc positive {o.key}")
    R.check(o.norm(1, 0) == 1, f"q(1,0) {o.key}")
    R.check(o.norm(0, 1) == o.D, f"q(0,1) {o.key}")

# Gram inequalities on a box
for o in ALL_ORDERS:
    ok_bound = True
    ok_gram = True
    corner_max = 0
    for a, b in product(range(-10, 11), repeat=2):
        q = o.norm(a, b)
        H = max(abs(a), abs(b))
        if q > o.C * H * H:
            ok_bound = False
        if q > o.lam_max * (a * a + b * b) + 1e-9:
            ok_gram = False
        if q < o.lam_min * (a * a + b * b) - 1e-9:
            ok_gram = False
        if H == 1:
            corner_max = max(corner_max, q)
    R.check(ok_bound, f"C bound failed {o.key}")
    R.check(ok_gram, f"Gram bound failed {o.key}")
    R.check(corner_max == o.C, f"corner max != C {o.key}: {corner_max} vs {o.C}")

# Unimodular basis-change checks: (a,b) reduced -> (A,B) new coords.
# Gaussian (1,i) -> (1,1+i): a=A+B, b=B, A=a-b, B=b.
# Eisenstein (1,zeta) -> (1,2+zeta): a=A+2B, b=B, A=a-2b, B=b.
for (k0, o_red, o_new, k) in [("GAU", GAU, GAU_NR, 1), ("EIS", EIS, EIS_NR, 2)]:
    ok = True
    for a, b in product(range(-12, 13), repeat=2):
        A = a - k * b
        Bc = b
        if o_red.norm(a, b) != o_new.norm(A, Bc):
            ok = False
        # inverse transform
        a2 = A + k * Bc
        b2 = Bc
        if (a2, b2) != (a, b):
            ok = False
    R.check(ok, f"basis change norm mismatch {k0}")

out()
out("Unimodular non-reduced basis changes preserve N but change coefficient height:")
for (o_red, o_new, k, ex) in [(GAU, GAU_NR, 1, (3, 2)), (EIS, EIS_NR, 2, (5, -1))]:
    a, b = ex
    A, Bc = a - k * b, b
    out(f"  {o_red.key}->{o_new.key}: alpha={a}+{b}*tau_red, N={o_red.norm(a,b)}; "
        f"new coords ({A},{Bc}), max|.| {max(abs(A),abs(Bc))} vs {max(abs(a),abs(b))}; "
        f"C_tau {o_red.C} -> {o_new.C}, sqrt(N/C) "
        f"{math.sqrt(o_red.norm(a,b)/o_red.C):.3f} -> "
        f"{math.sqrt(o_red.norm(a,b)/o_new.C):.3f}")
out()

# ======================================================================
# SECTION 2: modular norm forms and exact small ideal minima
# ======================================================================

out("[2] Modular norm forms q(A,B) mod r: split / ramified / inert / conductor")
out("    (# nonzero residue solutions in F_r^2; min positive q in nonzero")
out("    solutions mod r; class-number-1 orders attain r on each line)")
out()
PRIMES_CHECK = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]

def mod_form_stats(o, r, small_box=45):
    sols = []
    for a in range(r):
        for b in range(r):
            if (a or b) and o.norm(a, b) % r == 0:
                sols.append((a, b))
    # lift to small box for min norm in residue classes
    lifted = []
    if sols:
        for a0, b0 in sols:
            best = None
            for a in range(-small_box, small_box + 1):
                if a % r != a0:
                    continue
                for b in range(-small_box, small_box + 1):
                    if b % r != b0:
                        continue
                    q = o.norm(a, b)
                    if q > 0 and (best is None or q < best):
                        best = q
            if best is not None:
                lifted.append(best)
    nz = len(sols)
    if nz == 0:
        kind = "inert"
        minline = None
    else:
        # count lines: #sols/(r-1) = 1 or 2
        nlines = nz / (r - 1)
        kind = "ramified/conductor" if nlines == 1 else "split"
        minline = min(lifted) if lifted else None
    return kind, nz, minline

for o in [EIS, GAU, O16, O20]:
    out(f"  Order {o.key}: {o.form_label()}, disc={o.disc}")
    out(f"    {'r':>3} {'kind':<19} {'#nz mod r':>9} {'min q>0 on lines':>16} {'note':<28}")
    for r in PRIMES_CHECK:
        if o is O16 and r == 2:
            continue
        kind, nz, minline = mod_form_stats(o, r)
        # structural checks
        if kind == "inert":
            R.check(nz == 0, f"inert nz {o.key} {r}")
            # r | q(a,b) -> r^2 | q(a,b) and r|a,b for a box
            ok = True
            for a, b in product(range(-25, 26), repeat=2):
                q = o.norm(a, b)
                if q % r == 0:
                    if q % (r * r) != 0 or a % r != 0 or b % r != 0:
                        ok = False
            R.check(ok, f"inert r^2 divisibility {o.key} {r}")
            note = "r|N => r^2|N, r|A,B"
        elif kind == "ramified/conductor":
            R.check(nz == r - 1, f"ramified nz {o.key} {r}")
            note = "single line (all r-1 mults)"
        else:
            R.check(nz == 2 * (r - 1), f"split nz {o.key} {r}")
            note = "two lines"
        if o in (EIS, GAU, O16):
            if kind in ("split", "ramified/conductor"):
                R.check(minline == r, f"principal minline {o.key} {r}: {minline}")
                note += f"; min N = r = {r}"
        if o is O20:
            if r == 3:
                R.check(minline == 6, f"O20 r3 min expected 6 got {minline}")
                note = "split, NONPRINCIPAL: min N=6 > r=3"
            elif r == 5:
                R.check(minline == 5, f"O20 r5 min expected 5 got {minline}")
                note = "ramified (5)=p^2 principal: min N=5"
            elif kind in ("split", "ramified/conductor"):
                note += f"; min N={minline}"
        out(f"    {r:>3} {kind:<19} {nz:>9} {str(minline):>16} {note:<28}")

# Explicit O_-20 nonprincipal detail
out()
out("  O_-20 = Z[sqrt(-5)], r=3 split into two nonprincipal prime ideals:")
o = O20
min3 = min(o.norm(a, b) for a in range(-20, 21) for b in range(-20, 21)
           if (a or b) and o.norm(a, b) % 3 == 0)
min3_l1 = sorted((o.norm(a, b), a, b) for a in range(-8, 9) for b in range(-8, 9)
                 if (a or b) and o.norm(a, b) % 3 == 0)[:8]
R.check(min3 == 6, "O20 r3 min norm 6")
mink_bound = (2 / math.pi) * math.sqrt(abs(o.disc)) * 3
R.check(min3 <= mink_bound, "O20 Minkowski bound")
out(f"    q(a,b)=a^2+5b^2; solutions mod 3: a = +/- b (mod 3).")
out(f"    smallest nonzero solutions: {min3_l1}; min N = {min3}.")
out(f"    Minkowski disk bound (2/pi)*sqrt(|disc|)*r = {mink_bound:.3f}; "
    f"r=3 < minN=6 <= bound (sharpness of N=r fails; N>=r holds).")
out()

# ======================================================================
# SECTION 3: finite-field annihilator enumeration
# ======================================================================

def roots_mod(p, poly):
    return [x for x in range(p) if poly(x) % p == 0]


def norm_Trace_check_j0(p, N, A_pi, B_pi, beta):
    return (A_pi * A_pi - A_pi * B_pi + B_pi * B_pi == p
            and 2 * A_pi - B_pi == p + 1 - N
            and (A_pi + B_pi * beta) % p == 0)


def norm_Trace_check_j1728(p, N, A_pi, B_pi, iota):
    return (A_pi * A_pi + B_pi * B_pi == p
            and 2 * A_pi == p + 1 - N
            and (A_pi + B_pi * iota) % p == 0)


def enumerate_ann(P, phiP, p, Ac, Bc, Rbox):
    """ALL (a,b) in [-Rbox,Rbox]^2 \\ {(0,0)} with [a]P + [b]phi(P) = O."""
    table = {}
    for a in range(-Rbox, Rbox + 1):
        Q = mul(a, P, p, Ac, Bc)
        table.setdefault(Q, []).append(a)
    sols = []
    for b in range(-Rbox, Rbox + 1):
        Qb = mul(b, phiP, p, Ac, Bc)
        target = neg(Qb, p)
        for a in table.get(target, []):
            if a != 0 or b != 0:
                sols.append((a, b))
    return sols


def residue_analysis(sols, n):
    """Return (all_zero_mod_n, residue set, closure_ok, count).
    n prime or squarefree composite."""
    res = set((a % n, b % n) for a, b in sols)
    allzero = all(r == (0, 0) for r in res)
    closed = True
    rlist = list(res)
    for x in rlist:
        for y in rlist:
            if ((x[0] + y[0]) % n, (x[1] + y[1]) % n) not in res:
                closed = False
                break
        if not closed:
            break
    return allzero, res, closed, len(res)


def analyze_prime_factors(res, n):
    """For squarefree composite n verify each prime projection is {0} or 1D line."""
    facts = []
    for q in factor(n):
        mods = set((a % q, b % q) for a, b in res)
        # closure under addition mod q
        closed = True
        ml = list(mods)
        for x in ml:
            for y in ml:
                if ((x[0] + y[0]) % q, (x[1] + y[1]) % q) not in mods:
                    closed = False
        if not closed or (len(mods) not in (1, q)):
            return False, facts
        facts.append((q, 1 if len(mods) == 1 else q))
    return True, facts


CASES_RESULTS = []


def run_case(name, kind, p, Ac, Bc, param, N, n_order, type_expected,
             selector=None, Rbox=80, gamma_tests=None, verbose=True):
    """kind: 'j0','j1728','O16','O20'."""
    pts = all_points(p, Ac, Bc)
    R.check(len(pts) + 1 == N, f"{name}: #E mismatch {len(pts)+1} vs {N}")
    R.check((4 * Ac ** 3 + 27 * Bc ** 2) % p != 0, f"{name}: singular")

    if kind == "j0":
        beta = param
        o = EIS
        phi = lambda Q: None if Q is None else ((beta * Q[0]) % p, Q[1])
        pi_ok = norm_Trace_check_j0(p, N, CASES_RESULTS_PI[name][0],
                                    CASES_RESULTS_PI[name][1], beta)
        R.check(pi_ok, f"{name}: pi trace/norm/orientation")
    elif kind == "j1728":
        iota = param
        o = GAU
        phi = lambda Q: None if Q is None else ((-Q[0]) % p, (iota * Q[1]) % p)
        pi_ok = norm_Trace_check_j1728(p, N, CASES_RESULTS_PI[name][0],
                                       CASES_RESULTS_PI[name][1], iota)
        R.check(pi_ok, f"{name}: pi trace/norm/orientation")
    elif kind == "O16":
        csc = param
        o = O16
        phi = lambda Q: mul(csc, Q, p, Ac, Bc)
    elif kind == "O20":
        csc = param
        o = O20
        phi = lambda Q: mul(csc, Q, p, Ac, Bc)
    else:
        raise ValueError(kind)

    Tvec = CASES_RESULTS_T[name]
    Ta, Tb = Tvec
    # T kills every rational point
    ann_all = True
    for Q in pts:
        if add(mul(Ta, Q, p, Ac, Bc), mul(Tb, phi(Q), p, Ac, Bc), p, Ac, Bc) is not None:
            ann_all = False
            break
    R.check(ann_all, f"{name}: T does not kill all rational points")

    exact = [Q for Q in pts if point_order(Q, p, Ac, Bc, N) == n_order]
    R.check(len(exact) > 0, f"{name}: no point of order {n_order}")
    if n_order in factor(n_order):
        R.check(len(exact) % (n_order - 1) == 0,
                f"{name}: exact order count not multiple of n-1")
    else:
        phi_n = n_order
        for q in factor(n_order):
            phi_n = phi_n // q * (q - 1)
        R.check(len(exact) == phi_n,
                f"{name}: exact order count {len(exact)} != phi(n)={phi_n}")

    if selector is None:
        P = exact[0]
    else:
        P = None
        for Q in exact:
            if selector(Q, phi, p, Ac, Bc):
                P = Q
                break
    R.check(P is not None, f"{name}: selector found no P")
    phiP = phi(P)
    R.check(mul(n_order, P, p, Ac, Bc) is None, f"{name}: P order check")
    if kind in ("j0", "j1728", "O16"):
        R.check(phiP is not None, f"{name}: phi(P)=O")
    # O16/O20: phi is scalar multiplication on E(F_p); tau(P)=O is allowed
    # (e.g. O20 r=5: tau=sqrt(-5) kills every order-5 rational point).

    # Gammas used in selectors / counterexample tests
    if gamma_tests is not None:
        for (ga, gb, want) in gamma_tests:
            val = add(mul(ga, P, p, Ac, Bc), mul(gb, phiP, p, Ac, Bc), p, Ac, Bc)
            R.check((val is None) == want,
                    f"{name}: gamma ({ga},{gb}) kill={val is None}, want {want}")

    sols = enumerate_ann(P, phiP, p, Ac, Bc, Rbox)
    norms = [o.norm(a, b) for a, b in sols]
    hts = [max(abs(a), abs(b)) for a, b in sols]
    minN = min(norms)
    minH = min(hts)
    best = sorted(sols, key=lambda ab: (o.norm(*ab), max(abs(ab[0]), abs(ab[1])), ab))[:8]

    # Necessary conditions: n | N(alpha), N >= n for every nonzero annihilator
    ok_div = all(q % n_order == 0 for q in norms)
    ok_size = all(q >= n_order for q in norms)
    R.check(ok_div, f"{name}: n does not divide every annihilator norm")
    R.check(ok_size, f"{name}: annihilator norm below n")

    allzero, res, closed, nres = residue_analysis(sols, n_order)
    R.check(closed, f"{name}: residue classes not closed under addition")

    H_lb_general = ceil_sqrt_div(n_order, o.C)
    R.check(minH >= H_lb_general,
            f"{name}: height {minH} below analytic bound {H_lb_general}")
    R.check(all(o.norm(a, b) <= o.C * max(abs(a), abs(b)) ** 2 for a, b in sols),
            f"{name}: C bound on sols")

    strong_lb = None
    if type_expected == "rO":
        r = n_order
        R.check(allzero, f"{name}: expected rO but nonzero residues")
        R.check(all(a % r == 0 and b % r == 0 for a, b in sols),
                f"{name}: rO coefficients not all divisible by r")
        R.check(minN == r * r, f"{name}: rO minN {minN} != r^2")
        R.check(minH == r, f"{name}: rO minH {minH} != r")
        strong_lb = r
        R.check(minH >= strong_lb, f"{name}: rO strong height bound")
        resdesc = "rO"
    elif type_expected == "line":
        r = n_order
        R.check(not allzero and nres == r, f"{name}: line residues count {nres}")
        R.check(minN % r == 0 and minN >= r, f"{name}: line minN")
        resdesc = "line"
    elif type_expected == "line_principal":
        r = n_order
        R.check(not allzero and nres == r, f"{name}: line residues count {nres}")
        R.check(minN == r, f"{name}: minN {minN} != r")
        resdesc = "line"
    elif type_expected == "line_nonprincipal":
        r = n_order
        R.check(not allzero and nres == r, f"{name}: line residues count {nres}")
        R.check(minN == 6 and minN > r, f"{name}: nonprincipal minN {minN}")
        resdesc = "line*"
    elif type_expected == "composite":
        N_ord = n_order
        R.check(nres == N_ord, f"{name}: composite residues count {nres} != {N_ord}")
        okpf, facts = analyze_prime_factors(res, N_ord)
        R.check(okpf, f"{name}: composite prime projections not lines/zero {facts}")
        R.check(minN == N_ord, f"{name}: composite minN {minN} != {N_ord}")
        resdesc = "index n"
    else:
        raise ValueError(type_expected)

    # canonical expansion of T at Y=5,7 for quick view
    def m_note(v):
        return ceil_log_ge(5, v)

    rec = dict(name=name, kind=kind, p=p, Ac=Ac, Bc=Bc, N=N, n=n_order,
               o=o, T=Tvec, P=P, phiP=phiP, sols=sols, minN=minN, minH=minH,
               best=best, allzero=allzero, res=res, nres=nres, resdesc=resdesc,
               H_lb=H_lb_general, strong_lb=strong_lb, exact=exact,
               phi=phi, type=type_expected)
    CASES_RESULTS.append(rec)
    if verbose:
        Tstr = f"({Ta},{Tb})"
        bstr = "; ".join(f"({a},{b})N={o.norm(a,b)}" for a, b in best[:4])
        out(f"  {name:<26} p={p:>3} #E={N:>3} n={n_order:>2} T={Tstr:<8} "
            f"type={resdesc:<7} minN={minN:>2} minH={minH:>2} "
            f"lbH={H_lb_general:>2}")
        out(f"      best: {bstr}")
    return rec


# Hardcoded pi/T data (verified in run_case)
CASES_RESULTS_PI = {
    "j0_p13_E7_r7": (3, -1),
    "j0_p13_E21_r3": (-3, 1),
    "j0_p13_E21_r7": (-3, 1),
    "j0_p13_E21_r21": (-3, 1),
    "j0_p31_E43_r43": (-5, 1),
    "j0_p43_E31_r31": (6, -1),
    "j0_p43_E49_r7_eig": (1, 7),
    "j0_p43_E49_r7_gen": (1, 7),
    "j0_p37_E27_r3_line": (7, 3),
    "j0_p37_E27_r3_gen": (7, 3),
    "j0_p31_E25_r5_inert": (6, 5),
    "j0_p31_E39_r39": (-6, -5),
    "j1728_p13_E20_r5": (-3, -2),
    "j1728_p17_E26_r13": (-4, 1),
    "j1728_p149_E164_r41": (-7, -10),
    "j1728_p37_E36_r3_inert": (1, 6),
    "j1728_p113_E98_r7_inert": (8, 7),
    "j1728_p101_E100_r5_eig": (1, 10),
    "j1728_p101_E100_r5_gen": (1, 10),
    "j1728_p109_E130_r65": (-10, -3),
    "O16_p13_E20_r5": (-3, 1),   # pi = -3 + tau, tau=2i acts as 4; T=(A_pi-1,B_pi)=(-4,1)
    "O20_p41_E30_r3": (6, 1),    # pi = 6 + tau, tau=sqrt(-5) acts as -5; T=(5,1)
    "O20_p41_E30_r5": (6, 1),
}
# pi given in the SAME basis as the order; T = pi - 1 = (Api-1, Bpi)
CASES_RESULTS_T = {k: (v[0] - 1, v[1]) for k, v in CASES_RESULTS_PI.items()}

out("[3] Finite-field CM curves: exact annihilator enumeration (box |a|,|b|<=80)")
out("    pi = Api + Bpi*tau; T = pi-1 = (Api-1,Bpi).  For O16/O20, tau is the")
out("    explicit rational endomorphism pi+3 / pi-6 acting as scalar 4 / -5.")
out()

# --- helper curve/params ---
# j0 beta values: p=13 beta=3; p=31 beta=5; p=43 beta=6; p=37 beta=10
# j1728 iota: p=13->5, p=17->4, p=149->44, p=37->6, p=113->15, p=101->10, p=109->33
# Non-max curves: O16 j=1/F13 y^2=x^3+7x+5 (#E=20); O20/F41 y^2=x^3+x+17 (#E=30)

def is_killed_by(ga, gb, Q, phi, p, Ac, Bc):
    return add(mul(ga, Q, p, Ac, Bc), mul(gb, phi(Q), p, Ac, Bc), p, Ac, Bc) is None


# 1-4: j0 p=13 b=6 (#E=7) and b=4 (#E=21)
run_case("j0_p13_E7_r7", "j0", 13, 0, 6, 3, 7, 7, "line_principal")
run_case("j0_p13_E21_r3", "j0", 13, 0, 4, 3, 21, 3, "line_principal")
run_case("j0_p13_E21_r7", "j0", 13, 0, 4, 3, 21, 7, "line_principal")
run_case("j0_p13_E21_r21", "j0", 13, 0, 4, 3, 21, 21, "composite")
# 5-6: j0 large prime subgroup r ~ p
run_case("j0_p31_E43_r43", "j0", 31, 0, 3, 5, 43, 43, "line_principal")
run_case("j0_p43_E31_r31", "j0", 43, 0, 7, 6, 31, 31, "line_principal")
# 7-8: j0 p=43 #E=49 full E[7]: eigenspace vs generic
run_case("j0_p43_E49_r7_eig", "j0", 43, 0, 3, 6, 49, 7, "line_principal",
         selector=lambda Q, phi, p, Ac, Bc: is_killed_by(3, 1, Q, phi, p, Ac, Bc),
         gamma_tests=[(3, 1, True), (2, -1, False), (8, 5, True)])
run_case("j0_p43_E49_r7_gen", "j0", 43, 0, 3, 6, 49, 7, "rO",
         selector=lambda Q, phi, p, Ac, Bc: (not is_killed_by(3, 1, Q, phi, p, Ac, Bc)
                                             and not is_killed_by(2, -1, Q, phi, p, Ac, Bc)),
         gamma_tests=[(3, 1, False), (2, -1, False), (8, 5, False), (7, 7, True)])
# 9-10: j0 p=37 #E=27 full E[3]: line (1-zeta) vs generic
run_case("j0_p37_E27_r3_line", "j0", 37, 0, 9, 10, 27, 3, "line_principal",
         selector=lambda Q, phi, p, Ac, Bc: is_killed_by(1, -1, Q, phi, p, Ac, Bc),
         gamma_tests=[(1, -1, True), (3, 0, True)])
run_case("j0_p37_E27_r3_gen", "j0", 37, 0, 9, 10, 27, 3, "rO",
         selector=lambda Q, phi, p, Ac, Bc: not is_killed_by(1, -1, Q, phi, p, Ac, Bc),
         gamma_tests=[(1, -1, False), (3, 0, True), (1, 2, False)])
# 11: j0 p=31 #E=25 inert 5
run_case("j0_p31_E25_r5_inert", "j0", 31, 0, 11, 5, 25, 5, "rO")
# 12: composite odd 39
run_case("j0_p31_E39_r39", "j0", 31, 0, 5, 5, 39, 39, "composite")
# 13-15: j1728 prime subgroups
run_case("j1728_p13_E20_r5", "j1728", 13, 1, 0, 5, 20, 5, "line_principal")
run_case("j1728_p17_E26_r13", "j1728", 17, 3, 0, 4, 26, 13, "line_principal")
run_case("j1728_p149_E164_r41", "j1728", 149, 1, 0, 44, 164, 41, "line_principal")
# 16-17: inert r (full E[r] rational)
run_case("j1728_p37_E36_r3_inert", "j1728", 37, 1, 0, 6, 36, 3, "rO")
run_case("j1728_p113_E98_r7_inert", "j1728", 113, 5, 0, 15, 98, 7, "rO")
# 18-19: split r=5 full E[5] rational
run_case("j1728_p101_E100_r5_eig", "j1728", 101, 1, 0, 10, 100, 5, "line_principal",
         selector=lambda Q, phi, p, Ac, Bc: is_killed_by(2, 1, Q, phi, p, Ac, Bc),
         gamma_tests=[(2, 1, True), (2, -1, False), (3, 4, True)])
run_case("j1728_p101_E100_r5_gen", "j1728", 101, 1, 0, 10, 100, 5, "rO",
         selector=lambda Q, phi, p, Ac, Bc: (not is_killed_by(2, 1, Q, phi, p, Ac, Bc)
                                             and not is_killed_by(2, -1, Q, phi, p, Ac, Bc)),
         gamma_tests=[(2, 1, False), (2, -1, False), (3, 4, False), (5, 0, True)])
# 20: composite odd 65
run_case("j1728_p109_E130_r65", "j1728", 109, 8, 0, 33, 130, 65, "composite")
# 21-22: non-maximal O_-16 (j=1/F13, #E=20, r=5), scalar tau=c*id on E(F_p)
run_case("O16_p13_E20_r5", "O16", 13, 7, 5, 4, 20, 5, "line_principal",
         gamma_tests=[(1, 1, True), (1, 0, False)])
# 23-24: O_-20 p=41 #E=30: r=3 nonprincipal; r=5 principal
run_case("O20_p41_E30_r3", "O20", 41, 1, 17, -5, 30, 3, "line_nonprincipal",
         gamma_tests=[(1, -1, True), (0, 1, False)])
run_case("O20_p41_E30_r5", "O20", 41, 1, 17, -5, 30, 5, "line_principal",
         gamma_tests=[(0, 1, True), (1, 0, False)])

# verify O16 curve has j=1 and O20 curve has j=40 (not 0,1728)
def jinv(p, A, B):
    return (1728 * 4 * A ** 3 * inv((4 * A ** 3 + 27 * B ** 2) % p, p)) % p

R.check(jinv(13, 7, 5) == 1, "O16 curve j != 1")
R.check(jinv(41, 1, 17) == 40, "O20 curve j != 40")
out()
out(f"  O16 curve y^2=x^3+7x+5 / F_13 has j={jinv(13,7,5)} (j != 0,1728), #E=20, trace -6;")
out("    Z[pi] has disc -16 and is already maximal order O_-16 = Z[2i]; tau=pi+3, tau^2=-4,")
out("    tau(P)=[4]P on E(F_13).  Coefficient pair (a,b) means a+b*tau.")
out(f"  O20 curve y^2=x^3+x+17 / F_41 has j={jinv(41,1,17)} (j != 0,1728), #E=30, trace 12;")
out("    Z[pi] has disc -20 = fundamental, class number 2; tau=pi-6, tau^2=-5,")
out("    tau(P)=[-5]P on E(F_41).")

# ---------------- full-torsion partition and counterexample checks ----------
out()
out("  Exact E[r] partition and wrong-line counterexamples:")
for rec, r, gammas, expected in [
    (next(x for x in CASES_RESULTS if x["name"] == "j0_p43_E49_r7_gen"),
     7, [(3, 1), (2, -1)], (6, 6, 36)),
    (next(x for x in CASES_RESULTS if x["name"] == "j0_p37_E27_r3_gen"),
     3, [(1, -1)], (2, 6)),
    (next(x for x in CASES_RESULTS if x["name"] == "j1728_p101_E100_r5_gen"),
     5, [(2, 1), (2, -1)], (4, 4, 16)),
]:
    o = rec["o"]
    p, Ac, Bc, N = rec["p"], rec["Ac"], rec["Bc"], rec["N"]
    phi = rec["phi"]
    exact = rec["exact"]
    counts = []
    for ga, gb in gammas:
        counts.append(sum(1 for Q in exact if is_killed_by(ga, gb, Q, phi, p, Ac, Bc)))
    if len(gammas) == 1:
        outside = len(exact) - counts[0]
        ok = (counts[0], outside) == expected
        out(f"    {rec['name']}: exact-order-{r} pts={len(exact)}; "
            f"ker({gammas[0]})\\{0}={counts[0]}, outside={outside} (expect {expected})")
    else:
        both = sum(1 for Q in exact if all(is_killed_by(ga, gb, Q, phi, p, Ac, Bc)
                                           for ga, gb in gammas))
        generic = len(exact) - counts[0] - counts[1] + both
        ok = (counts[0], counts[1], generic) == expected and both == 0
        out(f"    {rec['name']}: exact-order-{r} pts={len(exact)}; "
            f"ker g1\\{{0}}={counts[0]}, ker g2\\{{0}}={counts[1]}, "
            f"generic={generic}, both={both} (expect {expected})")
    R.check(ok, f"partition count mismatch {rec['name']}")

# inert cases: no nonzero norm < r^2 kills any order-r point; [r] kills all
for cname, r in [("j1728_p37_E36_r3_inert", 3), ("j1728_p113_E98_r7_inert", 7),
                 ("j0_p31_E25_r5_inert", 5)]:
    rec = next(x for x in CASES_RESULTS if x["name"] == cname)
    o = rec["o"]
    p, Ac, Bc, phi = rec["p"], rec["Ac"], rec["Bc"], rec["phi"]
    cand = [(a, b) for a in range(-r, r + 1) for b in range(-r, r + 1)
            if (a or b) and o.norm(a, b) < r * r]
    bad = 0
    for Q in rec["exact"]:
        for a, b in cand:
            if is_killed_by(a, b, Q, phi, p, Ac, Bc):
                bad += 1
    R.check(bad == 0, f"inert {cname}: small norm kills some P")
    R.check(len(cand) > 0, f"inert candidate set empty {cname}")
    allkill = all(is_killed_by(r, 0, Q, phi, p, Ac, Bc) for Q in rec["exact"])
    R.check(allkill, f"inert {cname}: [r] does not kill all")
    out(f"    {cname}: exact-order-{r} pts={len(rec['exact'])}; tested {len(cand)} "
        f"nonzero pairs with 0<N<{r*r}: kills={bad}; [r] kills all: {allkill}")

# wrong-line norm-r counterexample at p=17, r=13
rec17 = next(x for x in CASES_RESULTS if x["name"] == "j1728_p17_E26_r13")
p, Ac, Bc, phi = rec17["p"], rec17["Ac"], rec17["Bc"], rec17["phi"]
P17 = rec17["P"]
norm13 = [(a, b) for a in range(-8, 9) for b in range(-8, 9) if a * a + b * b == 13]
kill13 = [(a, b) for a, b in norm13 if is_killed_by(a, b, P17, phi, p, Ac, Bc)]
nonkill13 = [(a, b) for a, b in norm13 if not is_killed_by(a, b, P17, phi, p, Ac, Bc)]
R.check(len(norm13) == 8 and len(kill13) == 4 and len(nonkill13) == 4,
        "p17 norm13 wrong-line counts")
out(f"    j1728_p17_E26_r13: all integer solutions a^2+b^2=13: {len(norm13)}; "
    f"kill P: {kill13};")
out(f"      N=13==0 mod r but do NOT kill P: {nonkill13} (wrong prime line).")
out(f"    => r | N(alpha) is necessary, NOT sufficient; Ann(P) (exact line) is required.")
out()

# ======================================================================
# SECTION 4: signed pure-step chains, cancellation, equal endpoints
# ======================================================================

def canonical_chain(A, B, Y):
    """Canonical odd base-Y expansion of (A,B) in I,J coordinates.
    Returns list of (axis, coeff, place, value) with value=coeff*Y^place odd."""
    steps = []
    for axis, c in (("I", A), ("J", B)):
        if c == 0:
            continue
        s = 1 if c > 0 else -1
        n = abs(c)
        j = 0
        while n:
            d = n % Y
            if d:
                if d % 2 == 0:
                    steps.append((axis, s * (d - 1), j, s * (d - 1) * (Y ** j)))
                    steps.append((axis, s * 1, j, s * 1 * (Y ** j)))
                else:
                    steps.append((axis, s * d, j, s * d * (Y ** j)))
            n = (n - d) // Y
            j += 1
    return steps


def chain_stats(steps, Y, o=None, A=None, B=None):
    sI = sum(v for ax, c, j, v in steps if ax == "I")
    sJ = sum(v for ax, c, j, v in steps if ax == "J")
    tI = sum(1 for s in steps if s[0] == "I")
    tJ = sum(1 for s in steps if s[0] == "J")
    maxplace = max((j for ax, c, j, v in steps), default=-1)
    h = maxplace + 1
    L1 = sum(abs(v) for ax, c, j, v in steps)
    sumsq = sum(v * v for ax, c, j, v in steps)
    odd_ok = all((abs(v) % 2 == 1) and v != 0 for ax, c, j, v in steps)
    coeff_ok = all(0 < abs(c) < Y and abs(c) % 2 == 1 for ax, c, j, v in steps)
    endpoint_ok = True
    if A is not None:
        endpoint_ok = (sI == A and sJ == B)
    norm_end = o.norm(A, B) if o is not None and A is not None else None
    return dict(sI=sI, sJ=sJ, tI=tI, tJ=tJ, t=tI + tJ, maxplace=maxplace, h=h,
                L1=L1, sumsq=sumsq, odd_ok=odd_ok, coeff_ok=coeff_ok,
                endpoint_ok=endpoint_ok, norm_end=norm_end)


out("[4] Signed pure-step chains: canonical vs cancelled vs equal endpoints")
out()

# 4.1 canonical chain identity checks on a battery of endpoints and Y
test_endpoints = [(1, 0), (0, 1), (5, 0), (1, 1), (5, 5), (5, -1), (-5, 1),
                  (3, 2), (-8, -10), (4, -1), (7, 7), (65, 0), (-11, -3)]
for Y in [3, 5, 7, 11, 13]:
    for A, B in test_endpoints:
        st = canonical_chain(A, B, Y)
        cs = chain_stats(st, Y, EIS, A, B)
        R.check(cs["endpoint_ok"], f"canonical endpoint {A},{B} Y={Y}")
        R.check(cs["odd_ok"] and cs["coeff_ok"], f"canonical oddness {A},{B} Y={Y}")
        R.check(cs["t"] <= 4 * max(1, ceil_log_gt(Y, max(abs(A), abs(B)))),
                f"canonical step count {A},{B} Y={Y}")

out("  Canonical chain stats in Eisenstein basis (1,zeta) for T=(-5,1), (5,-1)")
out("  [p=17 Gaussian T lifted as integer pair] and (3,2) with N(3,2)=7:")
out(f"  {'endpoint':<10} {'Y':>3} {'tI':>3} {'tJ':>3} {'t':>3} {'h':>3} "
    f"{'L1':>5} {'sum d^2':>8} {'m_NOTE':>6} {'places':>6} {'N(end)':>7}")
for (A, B) in [(-5, 1), (3, 2), (5, -1)]:
    for Y in [3, 5, 7, 11]:
        st = canonical_chain(A, B, Y)
        cs = chain_stats(st, Y, EIS, A, B)
        H = max(abs(A), abs(B))
        out(f"  {str((A,B)):<10} {Y:>3} {cs['tI']:>3} {cs['tJ']:>3} {cs['t']:>3} "
            f"{cs['h']:>3} {cs['L1']:>5} {cs['sumsq']:>8} "
            f"{ceil_log_ge(Y,H):>6} {ceil_log_gt(Y,H):>6} {cs['norm_end']:>7}")
out()

# 4.2 cancellation chain for endpoint (1,0), Y=5
Y = 5
cancel_steps = [("I", 1, 1, 5), ("I", -1, 1, -9), ("I", 1, 1, 5)]  # 5 - 9 + 5 = 1; -9 odd
cs_c = chain_stats(cancel_steps, Y, EIS, 1, 0)
R.check(cs_c["endpoint_ok"] and cs_c["odd_ok"] and cs_c["t"] == 3 and cs_c["h"] == 2
        and cs_c["L1"] == 19 and cs_c["sumsq"] == 131, "cancel chain stats")
canon1 = chain_stats(canonical_chain(1, 0, Y), Y, EIS, 1, 0)
R.check(canon1["endpoint_ok"] and canon1["t"] == 1 and canon1["h"] == 1
        and canon1["L1"] == 1 and canon1["sumsq"] == 1, "canonical 1 chain")
out("  Equal endpoint (1,0) in Eisenstein basis, Y=5:")
out(f"    canonical: steps=[+1I], t=1, h=1, L1=1, sum d^2=1, N(endpoint)=1")
out(f"    cancelled: steps=[+5I,-9I,+5I], t=3, h=2, L1=19, sum d^2=131, "
    f"N(endpoint)=1")
out("    -> same endpoint and same endpoint norm; cancellation inflates L1, sum d^2,")
out("       t and max place/h without changing the endpoint.")
out()

# 4.3 same endpoint (5,0), Y=5: single step h=2,t=1 vs three small steps h=1,t=3
Y = 5
sA = canonical_chain(5, 0, Y)
csA = chain_stats(sA, Y, EIS, 5, 0)
sB = [("I", 1, 0, 1), ("I", 1, 0, 1), ("I", 1, 0, 3)]
csB = chain_stats(sB, Y, EIS, 5, 0)
R.check(csA["endpoint_ok"] and csB["endpoint_ok"], "equal endpoint 5,0")
R.check(csA["t"] == 1 and csA["h"] == 2, "chain A 5,0 stats")
R.check(csB["t"] == 3 and csB["h"] == 1 and csB["L1"] == 5 and csB["sumsq"] == 11,
        "chain B 5,0 stats")
# parity: 5 cannot be sum of 2 odd numbers
R.check(all((d1 + d2) % 2 == 0 for d1 in range(-9, 10, 2) for d2 in range(-9, 10, 2)),
        "sum of two odds even")
out("  Same endpoint (5,0), Y=5, same L1=5, different (t,h):")
out(f"    A: [ +5I ]            t=1, h=2, L1=5, sum d^2={csA['sumsq']}")
out(f"    B: [ +1I, +1I, +3I ]  t=3, h=1, L1=5, sum d^2={csB['sumsq']}")
out("    -> endpoint height H=5 (m_NOTE=ceil(log_5 5)=1, digit places=2) does not")
out("       determine h: h=2 with t=1 or h=1 with t=3.  Parity: sum of two odd")
out("       digits is even, so 5 needs an odd number of odd digits (t>=3 for h=1).")
out()

# 4.4 equal L1=10 and same endpoint (10,0), Y=5: [5,5] vs ten 1's
Y = 5
c1 = [("I", 1, 1, 5), ("I", 1, 1, 5)]
c2 = [("I", 1, 0, 1)] * 10
st1 = chain_stats(c1, Y, EIS, 10, 0)
st2 = chain_stats(c2, Y, EIS, 10, 0)
R.check(st1["endpoint_ok"] and st2["endpoint_ok"], "equal endpoint 10,0")
R.check(st1["L1"] == 10 and st2["L1"] == 10, "equal L1 10")
R.check(st1["h"] == 2 and st1["maxplace"] == 1, "c1 maxplace")
R.check(st2["h"] == 1 and st2["maxplace"] == 0, "c2 maxplace")
out("  Total L1 height does not determine max place (endpoint (10,0), Y=5, both L1=10):")
out(f"    [ +5I, +5I ]        t=2, maxplace=1, h=2, L1=10, sum d^2={st1['sumsq']}")
out(f"    ten [ +1I ] steps   t=10, maxplace=0, h=1, L1=10, sum d^2={st2['sumsq']}")
out("    -> total L1 alone implies no lower bound on max place/h; a bound on t")
out("       (or on step sizes) is required.  Bound: t(Y-2)Y^(h-1) >= H.")
out()

# 4.5 nonorthogonal norm cancellation: N(1+zeta)=1, N(5+5zeta)=25, N(5-5zeta)=75
R.check(EIS.norm(1, 1) == 1 and EIS.norm(5, 5) == 25 and EIS.norm(5, -5) == 75,
        "Eisenstein norm cancellation values")
R.check(GAU_NR.norm(1, -1) == 1, "non-reduced Gaussian norm cancellation")
out("  Nonorthogonal basis norm cancellation:")
out("    Eisenstein (1,zeta): 1+zeta is a unit, N(1,1)=1, while the two pure steps")
out("      +I, +J have sum of step degrees 1+1=2 > endpoint norm 1; L1=2.")
out("      N(5,5)=25 vs N(5,-5)=75: same coefficient height 5, different degree.")
out("    Non-reduced Gaussian (1,1+i): (A,B)=(1,-1) gives alpha=-i, N=1,")
out("      while pure steps +I, -J(=(1+i)) have step-degree sum 2.")
out("    -> sum |d_k|^2 (total step degree) can exceed N(endpoint); the annihilator")
out("       lower bound applies to N(endpoint), not to path norms.")
out()

# 4.6 matrix cancellation on P; pure-axis vs mixed
rec17 = next(x for x in CASES_RESULTS if x["name"] == "j1728_p17_E26_r13")
p, Ac, Bc, phi = rec17["p"], rec17["Ac"], rec17["Bc"], rec17["phi"]
P = rec17["P"]
phiP = rec17["phiP"]
r17 = 13
T17 = rec17["T"]  # (-5,1)
partI = mul(T17[0], P, p, Ac, Bc)
partJ = mul(T17[1], phiP, p, Ac, Bc)
full = add(partI, partJ, p, Ac, Bc)
R.check(partI is not None and partJ is not None and full is None,
        "p17 matrix cancellation partial/full")
# pure axis minimal
axisI = [m for m in range(1, r17) if mul(m, P, p, Ac, Bc) is None]
axisJ = [m for m in range(1, r17) if mul(m, phiP, p, Ac, Bc) is None]
R.check(axisI == [] and axisJ == [], "p17 pure axis <r kills")
R.check(mul(r17, P, p, Ac, Bc) is None and mul(r17, phiP, p, Ac, Bc) is None,
        "p17 pure axis r kills")
best17 = next(x for x in CASES_RESULTS if x["name"] == "j1728_p17_E26_r13")["best"]
best17_min = sorted(set((GAU.norm(a, b), a, b) for a, b in best17))[:4]
R.check(min(GAU.norm(a, b) for a, b in best17) == 13, "p17 min13")
out("  Matrix cancellation and pure-axis vs mixed steps (j=1728, p=17, #E=26, r=13):")
out(f"    P={P}, phi(P)={phiP}; T=(-5,1) in (1,i):")
out(f"      (-5)P = {partI} != O,  1*phi(P) = {partJ} != O,  sum T(P) = {full} = O.")
out(f"    Pure I-only scalar step endpoint (m,0) kills P iff 13|m: min degree 13^2=169,")
out(f"      coefficient height 13.  Pure J-only (0,m): same (m=13, degree 169).")
out(f"    Mixed endpoint from enumeration: {best17_min} (norm 13, height 3).")
out("    -> mixed I/J steps reach norm r and height ~sqrt(r); axis-only chains")
out("       need norm r^2 and height r (place count asymptotically doubled).")
out()

# 4.7 growing norms / multiples of annihilators
rec17 = next(x for x in CASES_RESULTS if x["name"] == "j1728_p17_E26_r13")
p, Ac, Bc, phi = rec17["p"], rec17["Ac"], rec17["Bc"], rec17["phi"]
P, phiP = rec17["P"], rec17["phiP"]
alpha0 = next((a, b) for a, b in best17 if GAU.norm(a, b) == 13)
out(f"  Growing norms: multiples k*alpha0, alpha0={alpha0}, N={GAU.norm(*alpha0)}; Y=5:")
out(f"    {'k':>3} {'k*a0':>10} {'N(k*a0)':>8} {'height':>6} {'m_NOTE':>6} {'places':>6} {'kills P':>7} {'h_canon':>7}")
for k in [1, 2, 3, 5, 10, 25]:
    a, b = k * alpha0[0], k * alpha0[1]
    kills = add(mul(a, P, p, Ac, Bc), mul(b, phiP, p, Ac, Bc), p, Ac, Bc) is None
    R.check(kills, f"multiple k={k} kills")
    R.check(GAU.norm(a, b) == k * k * 13, f"multiple norm k={k}")
    cs = chain_stats(canonical_chain(a, b, 5), 5, GAU, a, b)
    R.check(cs["endpoint_ok"], f"multiple chain k={k}")
    H = max(abs(a), abs(b))
    out(f"    {k:>3} {str((a,b)):>10} {GAU.norm(a,b):>8} {H:>6} "
        f"{ceil_log_ge(5,H):>6} {ceil_log_gt(5,H):>6} {str(kills):>7} {cs['h']:>7}")
# non-annihilating conjugate norm-13 element stays non-annihilating
conj = (3, -2)
kills_conj = add(mul(conj[0], P, p, Ac, Bc), mul(conj[1], phiP, p, Ac, Bc), p, Ac, Bc) is None
R.check(GAU.norm(*conj) == 13 and not kills_conj, "conjugate non-ann")
out(f"    conjugate (3,-2) has N=13 but kills P: {kills_conj} (wrong line).")
out("    -> all nonzero multiples of an annihilator remain annihilators; norm and")
out("       height grow, so the annihilator bound is one-sided (no upper bound on")
out("       norm/height).  Large norm on the wrong line does not kill P.")
out()

# ======================================================================
# SECTION 5: place bounds, step tradeoff, basis comparison
# ======================================================================

def step_h_lb(H_min, t, Y):
    """min h>=1 with t*(Y-2)*Y^(h-1) >= H_min."""
    h = 1
    cap = t * (Y - 2)
    while cap < H_min:
        cap *= Y
        h += 1
    return h


def step_t_lb(H_min, h, Y):
    """min t>=1 with t*(Y-2)*Y^(h-1) >= H_min."""
    cap1 = (Y - 2) * (Y ** (h - 1))
    return (H_min + cap1 - 1) // cap1


out("[5] Place-count lower bounds and t-vs-h tradeoff")
out("    For annihilator endpoint: H >= H_min=ceil(sqrt(r/C_tau)) (and H>=r if rO).")
out("    m_NOTE(H)=ceil(log_Y H) (min m>=0 with Y^m>=H, so m_NOTE(1)=0);")
out("    places(H)=floor(log_Y H)+1 (min m>=1 with H<Y^m); differ by <=1 at exact")
out("    powers.  h = max place+1.")
out()

# verify canonical chain bound and step_h_lb on all canonical chains of cases
sel_cases = [
    "j0_p43_E31_r31", "j1728_p17_E26_r13", "j1728_p149_E164_r41",
    "j1728_p101_E100_r5_gen", "j1728_p101_E100_r5_eig",
    "j0_p43_E49_r7_gen", "j0_p43_E49_r7_eig", "j1728_p37_E36_r3_inert",
    "j0_p13_E21_r21", "j1728_p109_E130_r65", "O20_p41_E30_r3",
]

out("  Place bounds for representative Y (Hlb uses N(alpha)>=n, so Hlb=ceil sqrt(n/C);")
out("  Hlb=r for rO; Hact=observed min height; HT=max(|Ta|,|Tb|); A=min-norm element):")
out(f"  {'case':<24} {'n':>2} {'C':>2} {'Hlb':>3} {'Hact':>4} {'HT':>3} "
    f"{'Y':>3} {'m_lb':>4} {'m_act':>5} {'tA':>2} {'hA':>2} {'h_lb(tA)':>8} "
    f"{'m_T':>3} {'t_T':>3} {'h_T':>3} {'check':>5}")
for cname in sel_cases:
    rec = next(x for x in CASES_RESULTS if x["name"] == cname)
    o = rec["o"]
    n = rec["n"]
    H_lb = rec["H_lb"]
    # effective lower bound on H: for rO use n (strong), else analytic sqrt bound
    H_eff = max(H_lb, rec["strong_lb"]) if rec["strong_lb"] is not None else H_lb
    H_act = rec["minH"]
    Ta, Tb = rec["T"]
    H_T = max(abs(Ta), abs(Tb))
    for Y in [3, 5, 7, 31]:
        m_lb = ceil_log_ge(Y, H_eff)
        m_act = ceil_log_ge(Y, H_act)
        m_T = ceil_log_ge(Y, H_T)
        csT = chain_stats(canonical_chain(Ta, Tb, Y), Y, o, Ta, Tb)
        abest = rec["best"][0]
        csA = chain_stats(canonical_chain(*abest, Y), Y, o, *abest)
        R.check(csT["endpoint_ok"] and csA["endpoint_ok"], f"chain endpoint {cname} {Y}")
        H_A = max(abs(abest[0]), abs(abest[1]))
        # actual min-norm element chain obeys bound with its actual endpoint height
        h_lb_t = step_h_lb(H_eff, csA["t"], Y)
        okstep = (csA["t"] * (Y - 2) * (Y ** (csA["h"] - 1)) >= H_A
                  and csA["h"] >= h_lb_t)
        R.check(okstep, f"step bound failed {cname} Y={Y}")
        okstepT = csT["t"] * (Y - 2) * (Y ** (csT["h"] - 1)) >= H_T and csT["h"] >= step_h_lb(H_T, csT["t"], Y)
        R.check(okstepT, f"step bound T failed {cname} Y={Y}")
        R.check(m_lb <= m_T + 2 and m_lb <= m_act + 2, f"place bound slack {cname} {Y}")
        out(f"  {cname:<24} {n:>2} {o.C:>2} {H_eff:>3} {H_act:>4} {H_T:>3} "
            f"{Y:>3} {m_lb:>4} {m_act:>5} {csA['t']:>2} {csA['h']:>2} {h_lb_t:>8} "
            f"{m_T:>3} {csT['t']:>3} {csT['h']:>3} "
            f"{'OK' if okstep and okstepT else 'BAD':>5}")
    out()

# basis geometry comparison on p=43 r=31 and p=149 r=41
out("  Basis-geometry effect on coefficient height (same annihilator lattice/degree):")
for cname, k, o_new, lbl in [("j0_p43_E31_r31", 2, EIS_NR, "(1,2+zeta)"),
                             ("j1728_p149_E164_r41", 1, GAU_NR, "(1,1+i)")]:
    rec = next(x for x in CASES_RESULTS if x["name"] == cname)
    o = rec["o"]
    r = rec["n"]
    sols = rec["sols"]
    minH_new = min(max(abs(a - k * b), abs(b)) for a, b in sols)
    minH_red = min(max(abs(a), abs(b)) for a, b in sols)
    Hlb_new = ceil_sqrt_div(r, o_new.C)
    R.check(o_new.norm(*(lambda a, b: (a - k * b, b))(*rec["best"][0])) == o.norm(*rec["best"][0]),
            f"basis transform norm {cname}")
    R.check(minH_new >= Hlb_new, f"basis height bound {cname}")
    out(f"    {cname}: n={r}; reduced minH={minH_red} (lb {rec['H_lb']}); "
        f"non-reduced {lbl} minH={minH_new} (lb {Hlb_new}, C={o_new.C});")
    out(f"      same N_min={rec['minN']}; coefficient height bound is basis-dependent,")
    out(f"      while N(alpha)=deg(alpha) and N>=n are basis-independent.")
out()

# t-vs-h tradeoff tables
out("  Step-count vs quotient-count frontier: t*(Y-2)*Y^(h-1) >= H_min")
for cname in ["j0_p43_E31_r31", "j1728_p149_E164_r41", "j1728_p37_E36_r3_inert"]:
    rec = next(x for x in CASES_RESULTS if x["name"] == cname)
    n = rec["n"]
    H_eff = max(rec["H_lb"], rec["strong_lb"]) if rec["strong_lb"] else rec["H_lb"]
    for Y in [3, 5, 7]:
        row = []
        for t in [1, 2, 4, 8, 16, 32, 64]:
            row.append((t, step_h_lb(H_eff, t, Y)))
        rowtxt = " ".join(f"t={t}:h>={h}" for t, h in row)
        out(f"    {cname} (n={n}, H_min={H_eff}), Y={Y}: {rowtxt}")
out("    -> For fixed t, h >= 1+ceil(log_Y(H_min/(t(Y-2)))).  To get h=1 one needs")
out("       t >= ceil(H_min/(Y-2)); more steps buy smaller h.  No lower bound on h")
out("       (or interval count) survives without a bound on t or step sizes.")
out()

# ======================================================================
# SECTION 6: asymptotic place ledger (log-domain, NOTE/C12-12 parameters)
# ======================================================================

def log2_big(x):
    """log2 of a positive Python int, safe for huge bit lengths."""
    bl = x.bit_length()
    if bl <= 1000:
        return math.log2(x)
    sh = bl - 60
    return sh + math.log2(x >> sh)


def ascii_ledger(digits):
    n = 10 ** digits
    L = (n - 1).bit_length()            # ceil(log2 n) = C12-12's L
    a = math.isqrt(n - 1) + 1           # ceil(sqrt n)
    # d = ceil(sqrt(24 n / L))
    q = (24 * n + L - 1) // L
    d = math.isqrt(q - 1) + 1 if q > 0 else 0
    g = (a + d - 1) // d                # ceil(a/d)
    E = (n + 2 * a - 1) // (2 * a)      # ceil(n/(2a))
    # B = 2^(2E)+1, log2 B = 2E + log2(1+2^(-2E)) = 2E to working precision
    # log2 Y = g * log2 B = g * 2E (relative error <= 2^(-2E), negligible)
    log2d = log2_big(d)
    log2L = math.log2(L)
    log2g = math.log2(g)
    log2E = log2_big(E)
    # log2(log2 Y) = log2(g) + log2(2E) = log2g + 1 + log2E
    log2_log2Y = log2g + 1.0 + log2E
    # n_bits lower reference for log2 r <= log2 p <= n-3 (NOTE: p < 2^(n-3))
    Nbits = n - 3
    log2Nbits = log2_big(Nbits)
    # log2 Y itself may overflow double; keep in log2 domain:
    # log2( (1/2) * Nbits / log2Y ) = log2Nbits - 1 - log2_log2Y
    log2_h1_lb = log2Nbits - 1.0 - log2_log2Y
    # ratio h1_lb / (d/2): log2 ratio = (log2Nbits - 1 - log2_log2Y) - (log2d - 1)
    log2_ratio = log2Nbits - log2_log2Y - log2d
    ratio = 2.0 ** log2_ratio if log2_ratio > -1000 else 0.0
    # inner exponent (h1_lb/2)*L vs X_n = sqrt(n L); log2 X_n = 0.5*(log2Nbits + log2L)
    log2_Xn = 0.5 * (log2Nbits + log2L)
    log2_inner_lb = log2_h1_lb + log2L - 1.0  # log2( (h1_lb/2) * L )
    inner_ratio = 2.0 ** (log2_inner_lb - log2_Xn)
    # gap in places: Delta = d/2 - h1_lb; log2 Delta = log2d -1 + log2(1-ratio)
    one_minus = 1.0 - ratio
    log2_Delta = log2d - 1.0 + (math.log2(one_minus) if one_minus > 0 else -999.0)
    log2_gap_exp = log2_Delta + log2L          # log2(Delta * L)
    # predicted gap ratio sqrt(24/L)*? just report
    return dict(digits=digits, L=L, log2d=log2d, g=g, log2_log2Y=log2_log2Y,
                ratio=ratio, log2_h1_lb=log2_h1_lb, log2_inner_lb=log2_inner_lb,
                inner_ratio=inner_ratio, log2_gap_exp=log2_gap_exp,
                log2_Xn=log2_Xn, log2_Delta=log2_Delta,
                sqrt24overL=math.sqrt(24.0 / L))


out("[6] Asymptotic place ledger (NOTE/C12-12 parameters; log2 domain)")
out("    n=10^k, L=ceil(log2 n), a=ceil(sqrt n), d=ceil(sqrt(24n/L)), g=ceil(a/d),")
out("    A_rad=2^ceil(n/(2a)), B=A_rad^2+1, Y=B^g.")
out("    Lower bound on h1 per term for pure-step annihilators of order r<=#E<p<2^(n-3):")
out("      h1 >= (1/2) log_Y r - O(1) >= (1/2)*(n-3)/log2Y - O(1)  [tame t]")
out("    log2 Y = g*log2 B = g*2E(1+o(1)), E=ceil(n/(2a)).")
out()
out(f"  {'k':>6} {'L':>6} {'g':>6} {'log2 d':>11} {'log2(log2 Y)':>14} "
    f"{'h1lb/(d/2)':>11} {'inner/Xn':>9} {'proxy/Xn':>9} {'gap/Xn':>9} {'sqrt(24/L)':>10}")
ledger_rows = []
for k in [6, 100, 10000]:
    row = ascii_ledger(k)
    ledger_rows.append(row)
    # inner lower bound ratio -> sqrt(6)/2 = 1.224745; proxy sqrt(6)=2.44949
    # proxy: (inner_lb + 6*log2Y) / X_n; log2(6 log2Y) = log2(6)+log2_log2Y
    log2_Y6 = math.log2(6.0) + row["log2_log2Y"]
    proxy_log2 = (log2_Y6 if log2_Y6 > row["log2_inner_lb"] else row["log2_inner_lb"]) + math.log2(
        1.0 + 2.0 ** (-abs(log2_Y6 - row["log2_inner_lb"])))
    proxy_ratio = 2.0 ** (proxy_log2 - row["log2_Xn"])
    gap_ratio = 2.0 ** (row["log2_gap_exp"] - row["log2_Xn"])
    row["proxy_ratio"] = proxy_ratio
    row["gap_ratio"] = gap_ratio
    out(f"  {k:>6} {row['L']:>6} {row['g']:>6} {row['log2d']:>11.4f} "
        f"{row['log2_log2Y']:>14.4f} {row['ratio']:>11.6f} "
        f"{row['inner_ratio']:>9.6f} {proxy_ratio:>9.6f} {gap_ratio:>9.2e} "
        f"{row['sqrt24overL']:>10.5f}")
out()

# Structural checks for the ledger
R.check(abs(ledger_rows[-1]["ratio"] - 1.0) < 0.05, "ledger ratio near 1")
R.check(ledger_rows[-1]["ratio"] < 1.0, "lower place bound below d/2")
R.check(abs(ledger_rows[-1]["inner_ratio"] - math.sqrt(6) / 2) < 0.03,
        "inner lower exponent ratio near sqrt6/2")
R.check(abs(ledger_rows[-1]["proxy_ratio"] - math.sqrt(6)) < 0.03,
        "proxy lower exponent ratio near sqrt6")
R.check(ledger_rows[-1]["gap_ratio"] < 0.1, "gap o(Xn) trend (size at k=10000)")
R.check(ledger_rows[0]["gap_ratio"] > ledger_rows[1]["gap_ratio"] >
        ledger_rows[2]["gap_ratio"], "gap ratio decreasing with k")
R.check(ledger_rows[-1]["gap_ratio"] * ledger_rows[-1]["sqrt24overL"] > 0, "gap positive")
# check sqrt6 and optimum of 6/alpha+alpha/4
alpha_star = math.sqrt(24)
R.check(abs((6 / alpha_star + alpha_star / 4) - math.sqrt(6)) < 1e-12,
        "sqrt6 optimum")
R.check(abs((10 / alpha_star) - 5 / math.sqrt(6)) < 1e-12, "outer term inactive")

out("  Reading of the ledger:")
out("    * h1_lb/(d/2) -> 1 (from below) with additive gap Delta=Theta(sqrt(n)/L)=d/sqrt(L)=o(d),")
out("      NOT O(1) places under NOTE's Y rounding; log2(Delta*L) - log2(Xn) -> -infinity,")
out("      i.e. the gap in the log2 time exponent is O(sqrt n)=o(Xn).")
out("    * Inner window exponent (h1/2)L >= (sqrt(6)/2 - o(1)) Xn (r ~ p, tame t).")
out("    * Pure-step cost proxy: Y^6 * n^(h1/2): exponent 6 log2Y + (h1/2)L")
out("      >= (6/alpha + alpha/4 - o(1)) Xn, minimized at alpha=sqrt(24) with value")
out("      sqrt(6) Xn.  The published CM gate has alpha=sqrt(24), h1<=d/2 and also")
out("      achieves sqrt(6) Xn.  Thus alpha=sqrt(24), place~d/2 is optimal within")
out("      this pure-step proxy only; Y^6 is imported from the published cost form")
out("      and is NOT independently lower-bounded here.")
out()

# ======================================================================
# Summary / verdict
# ======================================================================

elapsed = time.perf_counter() - START
out("=" * 78)
out(f"TOTAL ASSERTIONS: checks={R.checks} fails={R.fails}")
if R.fails:
    for m in R.msgs:
        out("  FAIL: " + m)
out(f"Runtime: {elapsed:.3f} s")
out("VERDICT: " + ("ALL C12-16 ANNIHILATOR LIMIT CHECKS PASSED" if R.fails == 0
                   else "FAILURES PRESENT"))
out("=" * 78)
sys.exit(1 if R.fails else 0)
