#!/usr/bin/env python3
"""
Arithmetic carry-separator toy for inverse scalar multiplication (Priority 6).

Model: the smallest x-only Montgomery ladder from the circuit study, written
as a word-level integer constraint system with explicit quotients and carries:

    mul: a*b = w + q*p,  0 <= a,b,w < p, 0 <= q <= p-2
    add: a + b = w + s*p, s in {0,1}
    sub: a + s*p = b + w, s in {0,1}
    mux: conditional swap controlled by a scalar bit
    eq : final X0 == target_x * Z0 (mod p), via an extra mul gate + equality

Everything here is exact for the tiny fixtures.  Measurements:
  1. circuit dimensions, boundary variables, raw boundary bits, inequality
     information (canonical range p/2^B);
  2. exact forward boundary states F_t over all 2^b scalar inputs, and exact
     target-consistent boundary states E_t(Q) for a fixed target Q;
  3. two local propagation heuristics on the explicit integer system:
     (a) interval / bounds propagation, (b) word-domain arc consistency (AC);
     their boundary candidate boxes are compared with exact counts;
  4. single-gate projection counts and inequality / fixed-modulus fractions;
  5. controls: random-constant ladder, random-wiring arithmetic circuit of
     equivalent dimensions, and a dense-modulus comparison.

No ECDLP algorithm or O(n^(1/3)) claim is made.
"""
from __future__ import annotations

import math
import random
import time
from collections import deque

# Fixtures from circuit_algebraic_toy.py:
# E_A: y^2 = x^3 + A*x^2 + x (mod p), #E_A(F_p) = 4n, n prime.
FIXTURES = [
    (127, 10, 37),
    (251, 38, 67),
    (509, 20, 131),
    (1021, 4, 269),
    (2039, 74, 523),
    (4093, 4, 1031),
]
AC_MAX_B = 9          # arc consistency only for p <= 509 (tiny B)
RANDOM_SEEDS = 3


# ---------------------------------------------------------------------------
# Tiny affine Montgomery arithmetic, only for fixture verification/generators
# ---------------------------------------------------------------------------
def is_square(a: int, p: int) -> bool:
    a %= p
    return a == 0 or pow(a, (p - 1) // 2, p) == 1


def sqrt_mod(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    for r in range(1, p):
        if r * r % p == a:
            return r
    raise ValueError("not a square")


def mont_add(P, Q, p: int, A: int):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + 2 * A * x1 + 1) % p
        lam = lam * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) % p * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - A - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return x3, y3


def mont_mul(k: int, P, p: int, A: int):
    R = None
    Q = P
    while k:
        if k & 1:
            R = mont_add(R, Q, p, A)
        Q = mont_add(Q, Q, p, A)
        k >>= 1
    return R


def find_generator(p: int, A: int, n: int):
    for x in range(p):
        rhs = (x * x * x + A * x * x + x) % p
        if rhs == 0 or not is_square(rhs, p):
            continue
        y = sqrt_mod(rhs, p)
        for yy in (y, (-y) % p):
            Q = mont_mul(4, (x, yy), p, A)
            if Q is None or Q[1] == 0:
                continue
            if mont_mul(n, Q, p, A) is None:
                return Q
    raise RuntimeError("no prime-order generator found")


# ---------------------------------------------------------------------------
# Explicit quotient/carry arithmetic circuit
# ---------------------------------------------------------------------------
class Circuit:
    """Word-level Montgomery ladder with explicit integer q/s constraints."""

    def __init__(self, p: int, B: int, b: int, A: int, xG: int, target_x: int):
        self.p = p
        self.B = B
        self.b = b
        self.A = A % p
        self.xG = xG % p
        self.target_x = target_x % p
        self.vt = []          # variable type: 'w','q','s','bit'
        self.fixed = {}       # var -> fixed integer value
        self.gates = []       # constraint tuples, topologically ordered
        self._const_cache = {}
        self.a24 = (self.A + 2) * pow(4, -1, p) % p
        self.bits = [self.newvar('bit') for _ in range(b)]
        self.bit_pos = {v: i for i, v in enumerate(self.bits)}
        self._build()

    def newvar(self, t: str) -> int:
        v = len(self.vt)
        self.vt.append(t)
        return v

    def const(self, value: int) -> int:
        value %= self.p
        if value in self._const_cache:
            return self._const_cache[value]
        v = self.newvar('w')
        self.fixed[v] = value
        self._const_cache[value] = v
        return v

    def const_fresh(self, value: int) -> int:
        v = self.newvar('w')
        self.fixed[v] = value % self.p
        return v

    def mul(self, a: int, b: int) -> int:
        w = self.newvar('w')
        q = self.newvar('q')
        self.gates.append(('mul', a, b, w, q))
        return w

    def fconst(self, a: int, c: int) -> int:
        return self.mul(a, self.const(c))

    def add(self, a: int, b: int) -> int:
        w = self.newvar('w')
        s = self.newvar('s')
        self.gates.append(('add', a, b, w, s))
        return w

    def sub(self, a: int, b: int) -> int:
        w = self.newvar('w')
        s = self.newvar('s')
        self.gates.append(('sub', a, b, w, s))
        return w

    def muxpair(self, bit: int, a: int, b: int):
        oa = self.newvar('w')
        ob = self.newvar('w')
        self.gates.append(('mux', bit, a, b, oa, ob))
        return oa, ob

    def _build(self):
        a24, xG = self.a24, self.xG
        R0 = (self.const(1), self.const(0))
        R1 = (self.const(xG), self.const(1))
        self.cuts = [(R0[0], R0[1], R1[0], R1[1])]
        for i in range(self.b - 1, -1, -1):
            bit = self.bits[i]
            # conditional swap before the ladder step
            s0x, s1x = self.muxpair(bit, R0[0], R1[0])
            s0z, s1z = self.muxpair(bit, R0[1], R1[1])
            # xDBL(s0): 5 mults, 4 add/sub
            Ap = self.add(s0x, s0z)
            Am = self.sub(s0x, s0z)
            AA = self.mul(Ap, Ap)
            BB = self.mul(Am, Am)
            C = self.sub(AA, BB)
            Xd = self.mul(AA, BB)
            tmp = self.fconst(C, a24)
            tmp2 = self.add(BB, tmp)
            Zd = self.mul(C, tmp2)
            # xADD(s0,s1): 5 mults, 6 add/sub (ZD=1 optimized)
            DA = self.sub(s0x, s0z)
            CB = self.add(s1x, s1z)
            T1 = self.mul(DA, CB)
            CB2 = self.sub(s1x, s1z)
            AA2 = self.add(s0x, s0z)
            T2 = self.mul(CB2, AA2)
            S = self.add(T1, T2)
            D = self.sub(T1, T2)
            Xa = self.mul(S, S)
            D2 = self.mul(D, D)
            Za = self.fconst(D2, xG)
            # conditional swap back (X pair and Z pair separately)
            R0X, R1X = self.muxpair(bit, Xd, Xa)
            R0Z, R1Z = self.muxpair(bit, Zd, Za)
            R0 = (R0X, R0Z)
            R1 = (R1X, R1Z)
            self.cuts.append((R0[0], R0[1], R1[0], R1[1]))
        # final target equation X0 == target_x * Z0 (mod p)
        self.outX, self.outZ = R0
        # fresh constant variable so the target can be changed for controls
        self.target_const = self.const_fresh(self.target_x)
        self.target_mul_gate_index = len(self.gates)
        Wt = self.mul(self.outZ, self.target_const)
        self.target_word = Wt
        self.gates.append(('eq', self.outX, Wt))

    def counts(self):
        c = {'mul': 0, 'add': 0, 'sub': 0, 'mux': 0, 'eq': 0}
        for g in self.gates:
            c[g[0]] += 1
        return c

    def n_word_vars(self):
        return sum(1 for t in self.vt if t == 'w')

    def n_q_vars(self):
        return sum(1 for t in self.vt if t == 'q')

    def n_s_vars(self):
        return sum(1 for t in self.vt if t == 's')


# ---------------------------------------------------------------------------
# Exact exhaustive simulation of every scalar input k in [0, 2^b)
# ---------------------------------------------------------------------------
def simulate(c: Circuit):
    p = c.p
    N = 1 << c.b
    V = len(c.vt)
    vals = [None] * V
    for v, t in enumerate(c.vt):
        if t == 'bit':
            pos = c.bit_pos[v]
            vals[v] = [(k >> pos) & 1 for k in range(N)]
        elif v in c.fixed:
            vals[v] = [c.fixed[v]] * N
    for g in c.gates:
        op = g[0]
        if op == 'mul':
            _, a, b, w, q = g
            A, B = vals[a], vals[b]
            vals[w] = [(x * y) % p for x, y in zip(A, B)]
            vals[q] = [(x * y) // p for x, y in zip(A, B)]
        elif op == 'add':
            _, a, b, w, s = g
            A, B = vals[a], vals[b]
            vals[w] = [(x + y) % p for x, y in zip(A, B)]
            vals[s] = [1 if x + y >= p else 0 for x, y in zip(A, B)]
        elif op == 'sub':
            _, a, b, w, s = g
            A, B = vals[a], vals[b]
            vals[w] = [(x - y) % p for x, y in zip(A, B)]
            vals[s] = [1 if x < y else 0 for x, y in zip(A, B)]
        elif op == 'mux':
            _, bit, a, b, oa, ob = g
            Bit, A, B = vals[bit], vals[a], vals[b]
            vals[oa] = [y if bt else x for bt, x, y in zip(Bit, A, B)]
            vals[ob] = [x if bt else y for bt, x, y in zip(Bit, A, B)]
        elif op == 'eq':
            pass
        else:
            raise ValueError(op)
    return vals


def exact_stats(c: Circuit, vals, target_ks=None, check_prefix=True):
    """Exact boundary-state counts over all inputs and for fixed target."""
    N = 1 << c.b
    eq_gate = [g for g in c.gates if g[0] == 'eq'][0]
    X, Wt = eq_gate[1], eq_gate[2]
    sol_ks = [k for k in range(N) if vals[X][k] == vals[Wt][k]]
    if target_ks is not None:
        assert set(sol_ks) == set(target_ks), (sol_ks, target_ks)
    cut_all = []
    cut_sol = []
    for t, cut in enumerate(c.cuts):
        if check_prefix:
            mask = (1 << (c.b - t)) - 1
            for k in range(N):
                kp = k & ~mask
                for v in cut:
                    if vals[v][k] != vals[v][kp]:
                        raise AssertionError("boundary state depends on suffix bits")
        tuples = [tuple(vals[v][k] for v in cut) for k in range(N)]
        allset = set(tuples)
        solset = set(tuples[k] for k in sol_ks)
        cut_all.append(len(allset))
        cut_sol.append(len(solset))
    return sol_ks, cut_all, cut_sol


# ---------------------------------------------------------------------------
# Propagation (a): interval / bounds propagation on integer domains
# ---------------------------------------------------------------------------
def ceil_div(a: int, b: int) -> int:
    return -((-a) // b)


def interval_propagate(c: Circuit, max_revisions: int = 200000, time_limit=5.0):
    p = c.p
    V = len(c.vt)
    lo = [0] * V
    hi = [0] * V
    for v, t in enumerate(c.vt):
        if v in c.fixed:
            lo[v] = hi[v] = c.fixed[v]
        elif t == 'w':
            lo[v], hi[v] = 0, p - 1
        elif t == 'q':
            lo[v], hi[v] = 0, p - 2
        else:  # s or bit
            lo[v], hi[v] = 0, 1
    cons = list(c.gates)
    incident = [[] for _ in range(V)]
    for ci, g in enumerate(cons):
        for v in g[1:]:
            incident[v].append(ci)
    q = deque(range(len(cons)))
    inq = [True] * len(cons)
    revisions = 0
    t0 = time.perf_counter()
    failed = False
    while q and revisions < max_revisions:
        if time.perf_counter() - t0 > time_limit:
            break
        ci = q.popleft()
        inq[ci] = False
        g = cons[ci]
        op = g[0]
        changed = []

        def upd(v, nl, nh):
            if nl < lo[v]:
                nl = lo[v]
            if nh > hi[v]:
                nh = hi[v]
            if nl > hi[v] or nh < lo[v]:
                nonlocal failed
                failed = True
                return False
            if nl > lo[v]:
                lo[v] = nl
                changed.append(v)
                return True
            if nh < hi[v]:
                hi[v] = nh
                changed.append(v)
                return True
            return False

        if op == 'mul':
            _, a, b, w, qv = g
            a0, a1 = lo[a], hi[a]
            b0, b1 = lo[b], hi[b]
            prod_lo, prod_hi = a0 * b0, a1 * b1
            # w = ab - q p
            upd(w, prod_lo - hi[qv] * p, prod_hi - lo[qv] * p)
            # q = (ab - w)/p
            upd(qv, ceil_div(prod_lo - hi[w], p), (prod_hi - lo[w]) // p)
            u_lo = max(prod_lo, lo[w] + lo[qv] * p)
            u_hi = min(prod_hi, hi[w] + hi[qv] * p)
            if u_lo > u_hi:
                failed = True
            else:
                if hi[b] > 0:
                    upd(a, ceil_div(u_lo, hi[b]),
                        p - 1 if lo[b] == 0 else u_hi // lo[b])
                if hi[a] > 0:
                    upd(b, ceil_div(u_lo, hi[a]),
                        p - 1 if lo[a] == 0 else u_hi // lo[a])
        elif op == 'add':
            _, a, b, w, s = g
            sum_lo, sum_hi = lo[a] + lo[b], hi[a] + hi[b]
            upd(w, sum_lo - hi[s] * p, sum_hi - lo[s] * p)
            upd(s, ceil_div(sum_lo - hi[w], p), (sum_hi - lo[w]) // p)
            wp_lo, wp_hi = lo[w] + lo[s] * p, hi[w] + hi[s] * p
            upd(a, wp_lo - hi[b], wp_hi - lo[b])
            upd(b, wp_lo - hi[a], wp_hi - lo[a])
        elif op == 'sub':
            # a + s p = b + w
            _, a, b, w, s = g
            upd(a, lo[b] + lo[w] - hi[s] * p, hi[b] + hi[w] - lo[s] * p)
            upd(b, lo[a] + lo[s] * p - hi[w], hi[a] + hi[s] * p - lo[w])
            upd(w, lo[a] + lo[s] * p - hi[b], hi[a] + hi[s] * p - lo[b])
            upd(s, ceil_div(lo[b] + lo[w] - hi[a], p),
                (hi[b] + hi[w] - lo[a]) // p)
        elif op == 'mux':
            _, bit, a, b, oa, ob = g
            if lo[bit] == hi[bit] == 0:
                upd(oa, lo[a], hi[a]); upd(ob, lo[b], hi[b])
                upd(a, lo[oa], hi[oa]); upd(b, lo[ob], hi[ob])
            elif lo[bit] == hi[bit] == 1:
                upd(oa, lo[b], hi[b]); upd(ob, lo[a], hi[a])
                upd(a, lo[ob], hi[ob]); upd(b, lo[oa], hi[oa])
            else:
                hlo, hhi = min(lo[a], lo[b]), max(hi[a], hi[b])
                upd(oa, hlo, hhi); upd(ob, hlo, hhi)
                olo, ohi = min(lo[oa], lo[ob]), max(hi[oa], hi[ob])
                upd(a, olo, ohi); upd(b, olo, ohi)
        elif op == 'eq':
            _, x, y = g
            nlo, nhi = max(lo[x], lo[y]), min(hi[x], hi[y])
            upd(x, nlo, nhi); upd(y, nlo, nhi)

        revisions += 1
        if failed:
            break
        if changed:
            for v in set(changed):
                for cj in incident[v]:
                    if not inq[cj]:
                        inq[cj] = True
                        q.append(cj)
    return {
        'lo': lo, 'hi': hi, 'revisions': revisions,
        'converged': (not q) and (not failed), 'failed': failed,
        'seconds': time.perf_counter() - t0,
    }


# ---------------------------------------------------------------------------
# Propagation (b): set-domain arc consistency (generalized AC)
# ---------------------------------------------------------------------------
def revise_mul(g, dom, p, invs):
    _, a, b, w, q = g
    A, B, W, Q = dom[a], dom[b], dom[w], dom[q]
    supA, supB, supW, supQ = set(), set(), set(), set()
    if len(A) * len(B) <= len(A) * len(W) and len(A) * len(B) <= len(B) * len(W):
        for x in A:
            for y in B:
                prod = x * y
                ww = prod % p
                if ww in W:
                    qq = prod // p
                    if qq in Q:
                        supA.add(x); supB.add(y); supW.add(ww); supQ.add(qq)
    elif len(A) * len(W) <= len(B) * len(W):
        for x in A:
            if x == 0:
                if 0 in W and 0 in Q and B:
                    supA.add(0); supW.add(0); supQ.add(0); supB.update(B)
                continue
            inv = invs[x]
            for ww in W:
                y = (ww * inv) % p
                if y in B:
                    qq = (x * y) // p
                    if qq in Q:
                        supA.add(x); supB.add(y); supW.add(ww); supQ.add(qq)
    else:
        for y in B:
            if y == 0:
                if 0 in W and 0 in Q and A:
                    supB.add(0); supW.add(0); supQ.add(0); supA.update(A)
                continue
            inv = invs[y]
            for ww in W:
                x = (ww * inv) % p
                if x in A:
                    qq = (x * y) // p
                    if qq in Q:
                        supA.add(x); supB.add(y); supW.add(ww); supQ.add(qq)
    out = []
    for v, old, sup in ((a, A, supA), (b, B, supB), (w, W, supW), (q, Q, supQ)):
        new = old & sup
        if len(new) != len(old):
            if not new:
                raise RuntimeError("empty domain in AC mul")
            dom[v] = new
            out.append(v)
    return out


def revise_linear(g, dom, p, is_add):
    """AC for add (a+b=w+s p) or sub (a+s p=b+w); s in {0,1}."""
    op, a, b, w, s = g
    A, B, W, S = dom[a], dom[b], dom[w], dom[s]
    supA, supB, supW, supS = set(), set(), set(), set()
    costAB = len(A) * len(B)
    costAW = len(A) * len(W) * len(S)
    costBW = len(B) * len(W) * len(S)
    if costAB <= costAW and costAB <= costBW:
        for x in A:
            for y in B:
                if is_add:
                    sm = x + y
                    ss = 1 if sm >= p else 0
                    ww = sm - ss * p
                else:
                    if x >= y:
                        ww, ss = x - y, 0
                    else:
                        ww, ss = x - y + p, 1
                if ww in W and ss in S:
                    supA.add(x); supB.add(y); supW.add(ww); supS.add(ss)
    elif costAW <= costBW:
        for x in A:
            for ww in W:
                for ss in S:
                    if is_add:
                        y = ww + ss * p - x
                    else:
                        y = x + ss * p - ww
                    if y in B:
                        supA.add(x); supB.add(y); supW.add(ww); supS.add(ss)
    else:
        for y in B:
            for ww in W:
                for ss in S:
                    if is_add:
                        x = ww + ss * p - y
                    else:
                        x = y + ww - ss * p
                    if x in A:
                        supA.add(x); supB.add(y); supW.add(ww); supS.add(ss)
    out = []
    for v, old, sup in ((a, A, supA), (b, B, supB), (w, W, supW), (s, S, supS)):
        new = old & sup
        if len(new) != len(old):
            if not new:
                raise RuntimeError("empty domain in AC linear")
            dom[v] = new
            out.append(v)
    return out


def revise_mux(g, dom):
    _, bit, a, b, oa, ob = g
    Bit, A, B, OA, OB = dom[bit], dom[a], dom[b], dom[oa], dom[ob]
    supBit, supA, supB, supOA, supOB = set(), set(), set(), set(), set()
    if 0 in Bit:
        x = A & OA
        y = B & OB
        if x and y:
            supBit.add(0)
            supA.update(x); supOA.update(x)
            supB.update(y); supOB.update(y)
    if 1 in Bit:
        y = B & OA
        x = A & OB
        if y and x:
            supBit.add(1)
            supB.update(y); supOA.update(y)
            supA.update(x); supOB.update(x)
    out = []
    for v, old, sup in ((bit, Bit, supBit), (a, A, supA), (b, B, supB),
                        (oa, OA, supOA), (ob, OB, supOB)):
        new = old & sup
        if len(new) != len(old):
            if not new:
                raise RuntimeError("empty domain in AC mux")
            dom[v] = new
            out.append(v)
    return out


def ac_propagate(c: Circuit, max_revisions: int = 500000, time_limit=12.0):
    p = c.p
    V = len(c.vt)
    full_w = set(range(p))
    full_q = set(range(p - 1))
    dom = []
    for v, t in enumerate(c.vt):
        if v in c.fixed:
            dom.append({c.fixed[v]})
        elif t == 'w':
            dom.append(set(full_w))
        elif t == 'q':
            dom.append(set(full_q))
        else:
            dom.append({0, 1})
    invs = [0] * p
    for x in range(1, p):
        invs[x] = pow(x, -1, p)
    cons = list(c.gates)
    incident = [[] for _ in range(V)]
    for ci, g in enumerate(cons):
        for v in g[1:]:
            incident[v].append(ci)
    q = deque(range(len(cons)))
    inq = [True] * len(cons)
    revisions = 0
    t0 = time.perf_counter()
    while q and revisions < max_revisions:
        if time.perf_counter() - t0 > time_limit:
            break
        ci = q.popleft()
        inq[ci] = False
        g = cons[ci]
        if g[0] == 'mul':
            changed = revise_mul(g, dom, p, invs)
        elif g[0] == 'add':
            changed = revise_linear(g, dom, p, True)
        elif g[0] == 'sub':
            changed = revise_linear(g, dom, p, False)
        elif g[0] == 'mux':
            changed = revise_mux(g, dom)
        elif g[0] == 'eq':
            _, x, y = g
            nx = dom[x] & dom[y]
            changed = []
            if len(nx) != len(dom[x]):
                dom[x] = nx; changed.append(x)
            if len(nx) != len(dom[y]):
                dom[y] = set(nx); changed.append(y)
        else:
            raise ValueError(g[0])
        revisions += 1
        for v in changed:
            for cj in incident[v]:
                if not inq[cj]:
                    inq[cj] = True
                    q.append(cj)
    return {
        'dom': dom, 'revisions': revisions, 'converged': (not q),
        'seconds': time.perf_counter() - t0,
    }


def boundary_box_count(cut, lo, hi):
    prod = 1
    sizes = []
    for v in cut:
        sz = hi[v] - lo[v] + 1
        sizes.append(sz)
        prod *= sz
    return prod, sizes


def boundary_set_count(cut, dom):
    prod = 1
    sizes = []
    for v in cut:
        sz = len(dom[v])
        sizes.append(sz)
        prod *= sz
    return prod, sizes


# ---------------------------------------------------------------------------
# Random arithmetic circuit controls of equivalent dimensions
# ---------------------------------------------------------------------------
def make_random_constant_circuit(p, B, b, seed):
    """Same ladder topology/dimensions, random A,xG,target (reachable target)."""
    rng = random.Random(seed)
    A_r = rng.randrange(1, p)
    xG_r = rng.randrange(1, p)
    c0 = Circuit(p, B, b, A_r, xG_r, 1)
    vals0 = simulate(c0)
    # choose a k* whose final Z != 0 and set target_x = X/Z
    candidates = [k for k in range(1 << b) if vals0[c0.outZ][k] != 0]
    kstar = rng.choice(candidates)
    X = vals0[c0.outX][kstar]
    Z = vals0[c0.outZ][kstar]
    target_x = X * pow(Z, -1, p) % p
    c = Circuit(p, B, b, A_r, xG_r, target_x)
    return c, kstar


def make_random_ladder_circuit(p, B, b, seed):
    """Random invertible arithmetic circuit with the exact ladder dimensions.

    Each scalar-bit step has 4 conditional-swap mux gates (2 before, 2 after),
    10 modular multiplications, 5 additions and 5 subtractions, exactly as the
    Montgomery ladder, and 5 fixed word constants (as in the realistic
    circuit).  The arithmetic block is a random composition of 10 invertible
    shear updates  t <- t +/- c*s  (c a nonzero random constant, s != t), so
    the scalar input map stays injective like a permutation arithmetic circuit
    while all wiring/constants are random.  Gate counts, variable counts,
    modulus, depth and cut schedule match the realistic circuit.
    """
    rng = random.Random(seed)
    c = object.__new__(Circuit)
    c.p, c.B, c.b = p, B, b
    c.vt, c.fixed, c.gates, c._const_cache = [], {}, [], {}
    c.bits = [c.newvar('bit') for _ in range(b)]
    c.bit_pos = {v: i for i, v in enumerate(c.bits)}
    r1, r2 = rng.sample(range(2, p), 2)
    c.const(1)
    c.const(0)
    v_r1 = c.const(r1)
    v_r2 = c.const(r2)
    coeff_words = [v_r1, v_r2, c.const(1)]
    state = [c.const(1), c.const(0), v_r1, c.const(1)]
    c.cuts = [tuple(state)]
    for i in range(b - 1, -1, -1):
        bit = c.bits[i]
        # conditional swap before (2 mux gates)
        s0x, s1x = c.muxpair(bit, state[0], state[2])
        s0z, s1z = c.muxpair(bit, state[1], state[3])
        st = [s0x, s0z, s1x, s1z]
        # 10 elementary invertible shear updates: t <- t +/- c*s,
        # each using 1 mul + 1 add/sub; totals: 10 mul, 5 add, 5 sub.
        signs = ['add'] * 5 + ['sub'] * 5
        rng.shuffle(signs)
        for op in signs:
            ti = rng.randrange(4)
            si = rng.randrange(3)
            if si >= ti:
                si += 1
            cw = rng.choice(coeff_words)
            prod = c.mul(cw, st[si])
            if op == 'add':
                st[ti] = c.add(st[ti], prod)
            else:
                st[ti] = c.sub(st[ti], prod)
        # conditional swap after (2 mux gates)
        r0x, r1x = c.muxpair(bit, st[0], st[2])
        r0z, r1z = c.muxpair(bit, st[1], st[3])
        state = [r0x, r0z, r1x, r1z]
        c.cuts.append(tuple(state))
    c.outX, c.outZ = state[0], state[1]
    # dummy descriptive fields (not curve arithmetic)
    c.A = r2
    c.xG = r1
    c.a24 = r2
    c.target_x = 1
    c.target_const = c.const_fresh(1)
    c.target_mul_gate_index = len(c.gates)
    Wt = c.mul(c.outZ, c.target_const)
    c.target_word = Wt
    c.gates.append(('eq', c.outX, Wt))
    # choose a reachable target value for the random circuit
    vals0 = simulate(c)
    candidates = [k for k in range(1 << b) if vals0[c.outZ][k] != 0]
    kstar = rng.choice(candidates)
    X = vals0[c.outX][kstar]
    Z = vals0[c.outZ][kstar]
    target_x = X * pow(Z, -1, p) % p
    c.fixed[c.target_const] = target_x
    c.target_x = target_x
    return c, kstar


# ---------------------------------------------------------------------------
# Fixture measurements
# ---------------------------------------------------------------------------
def run_one_fixture(p, A, n, do_ac=True):
    t_start = time.perf_counter()
    G = find_generator(p, A, n)
    B = p.bit_length()
    b = n.bit_length()
    xG = G[0]
    k_star = max(1, n // 3)
    Qstar = mont_mul(k_star, G, p, A)
    target_x = Qstar[0]
    c = Circuit(p, B, b, A, xG, target_x)
    vals = simulate(c)
    # Verify final X/Z ratio equals x([k]G) for all k (or infinity)
    for k in range(1 << b):
        Qk = mont_mul(k, G, p, A)
        Xv, Zv = vals[c.outX][k], vals[c.outZ][k]
        if Qk is None:
            ok = (Zv == 0)
        else:
            ok = (Zv != 0 and Xv * pow(Zv, -1, p) % p == Qk[0])
        if not ok:
            raise AssertionError(f"simulation mismatch p={p} k={k}")
    expected_ks = []
    for k in range(1 << b):
        Qk = mont_mul(k, G, p, A)
        if Qk is not None and Qk[0] == target_x:
            expected_ks.append(k)
    sol_ks, cut_all, cut_sol = exact_stats(c, vals, target_ks=expected_ks)
    ip = interval_propagate(c)
    ac = ac_propagate(c) if (do_ac and B <= AC_MAX_B) else None
    # Soundness check: every exact solution boundary word lies in both boxes.
    sound = ip['converged'] and (ac is None or ac['converged'])
    for cut in c.cuts:
        for k in sol_ks:
            for v in cut:
                val = vals[v][k]
                if not (ip['lo'][v] <= val <= ip['hi'][v]):
                    sound = False
                if ac is not None and val not in ac['dom'][v]:
                    sound = False
    assert sound, f"propagation lost an exact solution p={p}"
    rows = []
    for t, cut in enumerate(c.cuts):
        ib, isz = boundary_box_count(cut, ip['lo'], ip['hi'])
        if ac is not None:
            ab, asz = boundary_set_count(cut, ac['dom'])
        else:
            ab, asz = None, None
        rows.append({
            't': t, 'cut': cut,
            'exact_all': cut_all[t], 'w_exact_all': math.log2(cut_all[t]),
            'exact_sol': cut_sol[t],
            'int_box': ib, 'w_int': math.log2(ib), 'int_sizes': isz,
            'ac_box': ab,
            'w_ac': (math.log2(ab) if ab is not None else None),
            'ac_sizes': asz,
        })
    return {
        'p': p, 'A': A, 'n': n, 'B': B, 'b': b, 'G': G, 'xG': xG,
        'a24': c.a24, 'target_x': target_x, 'k_star': k_star,
        'counts': c.counts(), 'V': len(c.vt),
        'word_vars': c.n_word_vars(), 'q_vars': c.n_q_vars(),
        's_vars': c.n_s_vars(), 'sol_ks': sol_ks, 'rows': rows,
        'ip': ip, 'ac': ac, 'sound': sound,
        'seconds': time.perf_counter() - t_start,
    }


def run_control(c, kstar, do_ac):
    vals = simulate(c)
    sol_ks, cut_all, cut_sol = exact_stats(c, vals)
    ip = interval_propagate(c)
    ac = ac_propagate(c) if (do_ac and c.B <= AC_MAX_B) else None
    rows = []
    for t, cut in enumerate(c.cuts):
        ib, _ = boundary_box_count(cut, ip['lo'], ip['hi'])
        ab = boundary_set_count(cut, ac['dom'])[0] if ac is not None else None
        rows.append({
            't': t, 'exact_all': cut_all[t], 'exact_sol': cut_sol[t],
            'int_box': ib, 'ac_box': ab,
        })
    return {
        'rows': rows, 'sol_ks': sol_ks, 'kstar': kstar,
        'seconds_i': ip['seconds'], 'seconds_a': ac['seconds'] if ac else 0.0,
    }


# ---------------------------------------------------------------------------
# Single-gate exact boundary counts and inequality/fixed-modulus fractions
# ---------------------------------------------------------------------------
def single_gate_stats(p):
    B = p.bit_length()
    # mul: enumerate all canonical a,b
    wq = set()
    aw = set()
    for a in range(p):
        for b in range(p):
            prod = a * b
            ww = prod % p
            qq = prod // p
            wq.add((ww, qq))
            aw.add((a, ww))
    # add projection (w,s)
    ws_add = set()
    for a in range(p):
        for b in range(p):
            sm = a + b
            ws_add.add((sm % p, 1 if sm >= p else 0))
    # sub projection (w,s)
    ws_sub = set()
    for a in range(p):
        for b in range(p):
            ws_sub.add(((a - b) % p, 1 if a < b else 0))
    # raw B-bit triples with fixed-modulus relation w == a*b mod p
    raw_total = (1 << (3 * B))
    raw_valid = (1 << (2 * B))  # for each raw a,b, unique residue w < p < 2^B
    canon_total = p ** 3
    canon_valid = p ** 2
    # conditional on fixed-modulus relation, raw valid tuples with a,b canonical
    # equals p^2 out of 2^(2B) (w is then automatically canonical)
    return {
        'B': B, 'p': p,
        'mul_solutions': p * p,
        'proj_ab': p * p,
        'proj_wq': len(wq),
        'proj_aw': len(aw),
        'proj_w': p,
        'proj_q': p - 1,
        'add_solutions': p * p,
        'add_proj_ws': len(ws_add),
        'sub_solutions': p * p,
        'sub_proj_ws': len(ws_sub),
        'raw_total': raw_total,
        'raw_valid_modp': raw_valid,
        'canon_total': canon_total,
        'canon_valid_modp': canon_valid,
        'fixed_mod_elim_raw': 1.0 - raw_valid / raw_total,
        'fixed_mod_elim_canon': 1.0 - canon_valid / canon_total,
        'ineq_elim_given_fixed_mod_raw': 1.0 - (p * p) / raw_valid,
        'ineq_bits_retained_per_word': B - math.log2(p),
    }


def log2_int(x: int) -> float:
    return math.log2(x) if x > 0 else float('-inf')


def main():
    t_all = time.perf_counter()
    print("Arithmetic carry-separator toy (Priority 6)")
    print("Montgomery x-only ladder with explicit integer quotients q and carries s:")
    print("  mul: a*b = w + q*p (0<=q<=p-2)")
    print("  add: a+b = w + s*p,  sub: a+s*p = b+w,  s in {0,1}")
    print("Boundary at scalar-bit cuts: 4 projective words (X0,Z0,X1,Z1), raw 4B bits")
    print()

    # ---- Circuit dimensions ------------------------------------------------
    print("== Table 1. Circuit dimensions (realistic coordinate arithmetic) ==")
    print("p     B  b  n     gates  mul  add  sub  mux  eq  word_vars q_vars s_vars "
          "raw_boundary_bits  p/2^B  4(B-log2 p)bits  (p/2^B)^4")
    for (p, A, n) in FIXTURES:
        B = p.bit_length()
        b = n.bit_length()
        G = find_generator(p, A, n)
        c = Circuit(p, B, b, A, G[0], 1)
        cnt = c.counts()
        frac = p / (1 << B)
        ent = 4 * (B - math.log2(p))
        print(f"{p:<5} {B:<2} {b:<2} {n:<5} {len(c.gates):<6} {cnt['mul']:<4} "
              f"{cnt['add']:<4} {cnt['sub']:<4} {cnt['mux']:<4} {cnt['eq']:<3} "
              f"{c.n_word_vars():<9} {c.n_q_vars():<6} {c.n_s_vars():<6} "
              f"{4*B:<18} {frac:<7.4f} {ent:<15.4f} {frac**4:.4f}")
    print()
    print("Raw boundary = 4 word variables = 4B Boolean bits. Per-bit circuits add")
    print("10b+1 quotient variables (B bits each) and 10b carry variables (1 bit each),")
    print("all local to a gate; none crosses a scalar-bit cut.")
    print()

    # ---- Inequality / fixed-modulus info ----------------------------------
    print("== Table 2. Inequalities and fixed modulus: single multiplication ==")
    print("For canonical a,b,w in [0,p), w = a*b mod p has p^2 solutions among p^3 triples;")
    print("among raw B-bit triples only those with a,b canonical satisfy all bounds.")
    print("p     B  p/2^B  mul_sol  proj_wq  proj_aw  fixed_mod_elim(raw)  "
          "fixed_mod_elim(canon)  ineq_elim_given_mod(raw)  B-log2 p bits/word")
    for (p, A, n) in FIXTURES[:5]:
        s = single_gate_stats(p)
        print(f"{p:<5} {s['B']:<2} {p/(1<<s['B']):<6.4f} {s['mul_solutions']:<8} "
              f"{s['proj_wq']:<8} {s['proj_aw']:<8} "
              f"{s['fixed_mod_elim_raw']:<20.6f} {s['fixed_mod_elim_canon']:<21.6f} "
              f"{s['ineq_elim_given_fixed_mod_raw']:<24.6f} "
              f"{s['ineq_bits_retained_per_word']:.4f}")
    print()
    print("Illustrative dense B-bit primes (not the sparse 2^B-c fixture family):")
    print("B  p_dense  p/2^B  4(B-log2 p)bits  (p/2^B)^4  ineq_elim_given_mod(raw)")
    for B, pd in ((7, 67), (8, 137), (9, 263), (10, 521)):
        frac = pd / (1 << B)
        ent = 4 * (B - math.log2(pd))
        print(f"{B:<2} {pd:<8} {frac:<7.4f} {ent:<15.4f} {frac**4:<10.4f} "
              f"{1 - (pd*pd)/(1 << (2*B)):.4f}")
    print()
    print("On the sparse fixtures p=2^B-c, the canonical inequalities remove only")
    print("~1-3% of raw boundary states and retain <0.1 bits at a 4-word boundary;")
    print("the fixed-modulus congruence removes ~B bits (a factor ~1/p), leaving")
    print("the full ~2B-bit multiplication boundary. Dense moduli make inequalities")
    print("moderately informative but still leave raw word entropy ~B bits/word.")
    print()

    # ---- Fixture exact + propagation tables -------------------------------
    results = []
    for idx, (p, A, n) in enumerate(FIXTURES):
        do_ac = (p.bit_length() <= AC_MAX_B)
        t0 = time.perf_counter()
        r = run_one_fixture(p, A, n, do_ac=do_ac)
        results.append(r)
        print(f"== Fixture p={p} B={r['B']} b={r['b']} n={n} A={A} "
              f"G={r['G']} a24={r['a24']} ==")
        print(f"target: k*={r['k_star']} xQ={r['target_x']}; exact solution scalars "
              f"k in [0,2^b): {r['sol_ks']} (count {len(r['sol_ks'])})")
        ac_txt = (f"AC rev={r['ac']['revisions']} conv={r['ac']['converged']} "
                  f"time={r['ac']['seconds']:.3f}s" if r['ac'] is not None
                  else "AC skipped (B>9)")
        print(f"interval prop rev={r['ip']['revisions']} "
              f"conv={r['ip']['converged']} time={r['ip']['seconds']:.3f}s; "
              f"{ac_txt}; soundness={r['sound']}")
        print("t  |F_t|exact  log2  |E_t(Q)|  int_box   log2   int_sizes      "
              "AC_box    log2   AC_sizes")
        for row in r['rows']:
            acb = row['ac_box'] if row['ac_box'] is not None else '-'
            wac = f"{row['w_ac']:<6.2f}" if row['w_ac'] is not None else '-     '
            acsz = str(row['ac_sizes']) if row['ac_sizes'] is not None else '-'
            print(f"{row['t']:<2} {row['exact_all']:<11} {row['w_exact_all']:<5.2f} "
                  f"{row['exact_sol']:<9} {row['int_box']:<9} {row['w_int']:<6.2f} "
                  f"{str(row['int_sizes']):<14} {str(acb):<9} {wac} {acsz}")
        print(f"fixture wall time: {time.perf_counter()-t0:.3f}s")
        print()

    # ---- Summary and thresholds -------------------------------------------
    print("== Table 3. Summary vs separator thresholds (mid-cut t=floor(b/2)) ==")
    print("p     B  b  b/3  b/6  4B(raw)  w_F(t)  w_F(max)  w_box_int  w_box_AC  "
          "w_E(Q)  max(w_box)/ (b/3)  verdict")
    for r in results:
        b = r['b']
        mid = r['rows'][b // 2]
        maxF = max(row['w_exact_all'] for row in r['rows'])
        max_box = max(row['w_int'] for row in r['rows'])
        if r['ac'] is not None:
            max_box_ac = max(row['w_ac'] for row in r['rows'])
        else:
            max_box_ac = float('nan')
        max_sol = max(row['exact_sol'] for row in r['rows'])
        w_sol = math.log2(max_sol) if max_sol > 0 else float('-inf')
        ratio = max_box / (b / 3)
        verdict = "FAIL >b/3" if max_box > b / 3 else "below"
        print(f"{r['p']:<5} {r['B']:<2} {b:<2} {b/3:<4.2f} {b/6:<4.2f} "
              f"{4*r['B']:<8} {mid['w_exact_all']:<7.2f} {maxF:<9.2f} "
              f"{max_box:<10.2f} {max_box_ac:<9.2f} {w_sol:<6.2f} {ratio:<19.2f} "
              f"{verdict}")
    print()
    print("w_F(t)  = log2 |F_t|, log2 of distinct boundary tuples over all 2^b inputs.")
    print("w_F(max)= log2 |F_b| = b (2^b distinct states for these fixtures).")
    print("w_box   = log2(product of boundary word domain sizes) after propagation.")
    print("w_E(Q)  = log2 of distinct boundary tuples among exact target solutions")
    print("          (<= log2 4 = 2 bits; obtaining them is the DLP/exhaustion).")
    print("w_exact_all at t=b is b, so any forward DP has width b at the output and")
    print("a midpoint bidirectional split still has forward/backward widths ~b/2.")
    print()

    # ---- Random arithmetic circuit controls --------------------------------
    print(f"== Table 4. Random arithmetic circuit controls ({RANDOM_SEEDS} seeds) ==")
    print("rand_const: same ladder topology/dimensions, random constants (reachable target).")
    print("rand_ladder: same gate/variable counts, random invertible shear arithmetic block;")
    print("the scalar map is injective-like, matching the permutation-like realistic circuit.")
    print("p     kind           seed  sols  exact_all(profile)  "
          "mid_int_box   mid_AC_box  AC_s")
    for (p, A, n) in FIXTURES[:3]:
        B = p.bit_length()
        b = n.bit_length()
        G = find_generator(p, A, n)
        for seed in range(RANDOM_SEEDS):
            # random constants control
            c_rc, ks = make_random_constant_circuit(p, B, b, seed)
            res = run_control(c_rc, ks, do_ac=(B <= 8))
            mid = res['rows'][b // 2]
            prof = [row['exact_all'] for row in res['rows']]
            print(f"{p:<5} {'rand_const':<13} {seed:<5} {len(res['sol_ks']):<5} "
                  f"{str(prof):<19} {mid['int_box']:<13} "
                  f"{str(mid['ac_box']):<11} {res['seconds_a']:.3f}")
            # random arithmetic circuit with the same ladder gate dimensions
            c_rw, ks2 = make_random_ladder_circuit(p, B, b, seed + 100)
            base_c = Circuit(p, B, b, A, G[0], 1)
            assert c_rw.counts() == base_c.counts()
            assert (c_rw.n_word_vars(), c_rw.n_q_vars(), c_rw.n_s_vars(),
                    len(c_rw.vt)) == (base_c.n_word_vars(), base_c.n_q_vars(),
                                      base_c.n_s_vars(), len(base_c.vt))
            res2 = run_control(c_rw, ks2, do_ac=(B <= 8))
            mid2 = res2['rows'][b // 2]
            prof2 = [row['exact_all'] for row in res2['rows']]
            print(f"{p:<5} {'rand_ladder':<13} {seed:<5} {len(res2['sol_ks']):<5} "
                  f"{str(prof2):<19} {mid2['int_box']:<13} "
                  f"{str(mid2['ac_box']):<11} {res2['seconds_a']:.3f}")
    print()

    # ---- DP cost derivation constants -------------------------------------
    print("== Table 5. DP cost model at measured midpoint boxes ==")
    print("For effective width w bits: DP time O(L 2^w C), memory O(2^w);")
    print("pairwise compatibility O(L 2^(2w) C); thresholds w<=b/3 and w<=b/6.")
    print("p     b  L(gates)  b/3  b/6  log2(2^w_int)=w_box  log2(L 2^w)  "
          "log2(L 2^(2w))")
    for r in results[:4]:
        b = r['b']
        mid = r['rows'][b // 2]
        w = mid['w_int']
        L = len(Circuit(r['p'], r['B'], b, r['A'], r['xG'], r['target_x']).gates)
        print(f"{r['p']:<5} {b:<2} {L:<9} {b/3:<4.2f} {b/6:<4.2f} {w:<22.2f} "
              f"{math.log2(L)+w:<13.2f} {math.log2(L)+2*w:<16.2f}")
    print()
    print(f"total wall time: {time.perf_counter()-t_all:.2f}s")


if __name__ == "__main__":
    main()
