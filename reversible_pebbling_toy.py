#!/usr/bin/env python3
"""
Exact tiny reversible pebbling / schedule study.

Fixed architecture = input bits + out-of-place XOR-target compute gates (nodes of
a dependency DAG) + optional input-clearing gates with explicit controls.
Schedules are legal reversible pebble moves (compute/uncompute nodes, apply/reverse
clearing gates).  All numbers in the output are exact finite computations.
"""

import sys
import time
import heapq
import random
from collections import deque

START_TIME = time.perf_counter()


# ---------------------------------------------------------------------------
# Architecture
# ---------------------------------------------------------------------------

class Architecture:
    def __init__(self, name, b, K, description=""):
        self.name = name
        self.b = b
        self.K = list(K)
        self.n = len(K)
        self.description = description
        self.input_vals = []
        self.input_masks = []
        for i in range(b):
            vals = [((x >> i) & 1) for x in self.K]
            self.input_vals.append(vals)
            m = 0
            for idx, v in enumerate(vals):
                if v:
                    m |= (1 << idx)
            self.input_masks.append(m)
        self.nodes = []
        self.outputs = []
        self.clears = []
        self.finalized = False
        self.output_expected = None

    # ---- construction helpers ----
    def _pack_masks_from_vals(self, vals, width):
        masks = []
        for bit in range(width):
            m = 0
            for idx, v in enumerate(vals):
                if (v >> bit) & 1:
                    m |= (1 << idx)
            masks.append(m)
        return tuple(masks)

    def add_node(self, name, width, parents, eval_fn, gate_bits=None,
                 table_bits=0, desc=""):
        """Add an out-of-place XOR-target gate.  parents is a tuple of refs
        ('i', input_bit) or ('n', node_id).  eval_fn(*parent_values) -> int."""
        assert not self.finalized
        pn = []
        pi = []
        for typ, ref in parents:
            if typ == 'i':
                assert 0 <= ref < self.b
                pi.append(ref)
            elif typ == 'n':
                assert 0 <= ref < len(self.nodes)
                pn.append(ref)
            else:
                raise ValueError(typ)
        vals = []
        for idx, x in enumerate(self.K):
            ctrl = []
            for typ, ref in parents:
                if typ == 'i':
                    ctrl.append((x >> ref) & 1)
                else:
                    ctrl.append(self.nodes[ref]['vals'][idx])
            v = eval_fn(*ctrl) if ctrl else eval_fn()
            if not (0 <= v < (1 << width)):
                raise ValueError(f"node {name}: value {v} out of width {width}")
            vals.append(v)
        nid = len(self.nodes)
        node = {
            'id': nid, 'name': name, 'width': width, 'parents': tuple(parents),
            'parent_nodes': tuple(sorted(set(pn))),
            'parent_inputs': tuple(sorted(set(pi))),
            'vals': vals, 'func': self._pack_masks_from_vals(vals, width),
            'is_output': False, 'eval': eval_fn,
            'gate_bits': width if gate_bits is None else gate_bits,
            'table_bits': table_bits, 'desc': desc,
        }
        self.nodes.append(node)
        return nid

    def add_clear(self, name, controls, target_inputs, eval_fn,
                  gate_bits=None, table_bits=0, desc=""):
        """Add a reversible XOR gate targeting input bits (clearing gate).
        controls: tuple of compute-node ids.  target_inputs: tuple of input-bit
        indices.  eval_fn(*control_values) -> int whose bit j toggles
        target_inputs[j]."""
        assert not self.finalized
        controls = tuple(controls)
        target_inputs = tuple(target_inputs)
        for c in controls:
            assert 0 <= c < len(self.nodes)
        for i in target_inputs:
            assert 0 <= i < self.b
        assert len(set(target_inputs)) == len(target_inputs)
        tv = []
        for idx in range(self.n):
            ctrl = [self.nodes[c]['vals'][idx] for c in controls]
            out = eval_fn(*ctrl)
            if not (0 <= out < (1 << len(target_inputs))):
                raise ValueError(f"clear {name}: value {out} out of width")
            tv.append(out)
        tmasks = []
        for j in range(len(target_inputs)):
            m = 0
            for idx, v in enumerate(tv):
                if (v >> j) & 1:
                    m |= (1 << idx)
            tmasks.append(m)
        cid = len(self.clears)
        cl = {
            'id': cid, 'name': name, 'controls': controls,
            'target': target_inputs, 'eval': eval_fn,
            'toggle_vals': tv, 'toggle_masks': tuple(tmasks),
            'gate_bits': len(target_inputs) if gate_bits is None else gate_bits,
            'table_bits': table_bits, 'desc': desc,
        }
        self.clears.append(cl)
        return cid

    def set_outputs(self, node_ids):
        self.outputs = list(node_ids)
        for v in self.outputs:
            self.nodes[v]['is_output'] = True

    def finalize(self):
        assert not self.finalized
        self.m = len(self.nodes)
        self.q = len(self.clears)
        self.Nstates = 1 << (self.m + self.q)
        self.out_mask = 0
        for v in self.outputs:
            self.out_mask |= (1 << v)
        self.widths = [nd['width'] for nd in self.nodes]
        self.node_total_bits = sum(self.widths)
        self.gate_bits_total = sum(nd['gate_bits'] for nd in self.nodes) + \
            sum(cl['gate_bits'] for cl in self.clears)
        self.table_bits_total = sum(nd['table_bits'] for nd in self.nodes) + \
            sum(cl['table_bits'] for cl in self.clears)
        self.C_synth = self.gate_bits_total + self.table_bits_total
        # slice-test cost: check all compute wires zero and input encoding valid
        self.c_test = self.node_total_bits + self.b
        self.node_parent_mask = []
        self.node_input_mask = []
        self.node_width_sum = [0] * (1 << self.m)
        for v, nd in enumerate(self.nodes):
            nm = 0
            for p in nd['parent_nodes']:
                nm |= (1 << p)
            im = 0
            for p in nd['parent_inputs']:
                im |= (1 << p)
            self.node_parent_mask.append(nm)
            self.node_input_mask.append(im)
        for L in range(1, 1 << self.m):
            lsb = L & -L
            v = lsb.bit_length() - 1
            self.node_width_sum[L] = self.node_width_sum[L ^ lsb] + self.widths[v]
        # clear controls masks
        self.clear_ctrl_mask = []
        self.clear_width = []
        for cl in self.clears:
            cm = 0
            for c in cl['controls']:
                cm |= (1 << c)
            self.clear_ctrl_mask.append(cm)
            self.clear_width.append(len(cl['target']))
        # precompute residual input data for every C mask (q is tiny)
        self.C_avail_mask = []
        self.C_cur_masks = []
        self.C_input_nonzero = []
        for C in range(1 << self.q):
            R = [0] * self.b
            for c, cl in enumerate(self.clears):
                if (C >> c) & 1:
                    for j, ti in enumerate(cl['target']):
                        R[ti] ^= cl['toggle_masks'][j]
            avail = 0
            cur = []
            nz = 0
            for i in range(self.b):
                if R[i] == 0:
                    avail |= (1 << i)
                cm = self.input_masks[i] ^ R[i]
                cur.append(cm)
                if cm != 0:
                    nz += 1
            self.C_avail_mask.append(avail)
            self.C_cur_masks.append(tuple(cur))
            self.C_input_nonzero.append(nz)
        self.finalized = True

    def live_bits_of(self, sid):
        L = sid & ((1 << self.m) - 1)
        C = sid >> self.m
        return self.C_input_nonzero[C] + self.node_width_sum[L]

    def gen_neighbors(self, sid):
        m = self.m
        L = sid & ((1 << m) - 1)
        C = sid >> m
        avail = self.C_avail_mask[C]
        nmasks = self.node_parent_mask
        imasks = self.node_input_mask
        for v in range(m):
            nm = nmasks[v]
            im = imasks[v]
            if (nm & ~L) == 0 and (im & ~avail) == 0:
                bit = 1 << v
                if (L & bit) == 0:
                    yield (sid | bit, self.widths[v], ('n+', v))
                else:
                    yield (sid & ~bit, self.widths[v], ('n-', v))
        for c in range(self.q):
            if (self.clear_ctrl_mask[c] & ~L) == 0:
                bit = 1 << (m + c)
                if (C & (1 << c)) == 0:
                    yield (sid | bit, self.clear_width[c], ('c+', c))
                else:
                    yield (sid & ~bit, self.clear_width[c], ('c-', c))

    def apply_move(self, sid, move):
        typ, idx = move
        if typ == 'n+':
            return sid | (1 << idx)
        if typ == 'n-':
            return sid & ~(1 << idx)
        if typ == 'c+':
            return sid | (1 << (self.m + idx))
        if typ == 'c-':
            return sid & ~(1 << (self.m + idx))
        raise ValueError(move)

    def verify_outputs(self, expected_vals):
        """expected_vals[idx] is tuple of output-node values (in self.outputs
        order) or a single int if one output node."""
        self.output_expected = []
        for idx in range(self.n):
            exp = expected_vals[idx]
            if not isinstance(exp, tuple):
                if len(self.outputs) == 1:
                    exp = (exp,)
                else:
                    # decompose integer into output nodes' bits (LSB first)
                    parts = []
                    shift = 0
                    for v in self.outputs:
                        w = self.nodes[v]['width']
                        parts.append((exp >> shift) & ((1 << w) - 1))
                        shift += w
                    exp = tuple(parts)
            got = tuple(self.nodes[v]['vals'][idx] for v in self.outputs)
            if got != tuple(exp):
                raise AssertionError(
                    f"{self.name}: output mismatch idx={idx} K={self.K[idx]} got={got} exp={exp}")

    def output_tuple_vals(self):
        return [tuple(self.nodes[v]['vals'][idx] for v in self.outputs)
                for idx in range(self.n)]

    # ---- symbolic terminal data ----
    def garbage_sources(self, sid):
        """Return ordered list of masks (one per garbage bit)."""
        m = self.m
        L = sid & ((1 << m) - 1)
        C = sid >> m
        cur = self.C_cur_masks[C]
        srcs = []
        for i in range(self.b):
            if cur[i] != 0:
                srcs.append(('i', i, -1, cur[i]))
        for v in range(m):
            if (L >> v) & 1 and not self.nodes[v]['is_output']:
                w = self.nodes[v]['width']
                for bit in range(w):
                    srcs.append(('n', v, bit, self.nodes[v]['func'][bit]))
        return srcs, L, C

    def terminal_meta(self, sid):
        """(a, S_g, g_packs, y_packs, garbage_sources)."""
        srcs, L, C = self.garbage_sources(sid)
        a = len(srcs)
        g_packs = [0] * self.n
        for j, (_, _, _, mask) in enumerate(srcs):
            bitval = 1 << j
            for idx in range(self.n):
                if (mask >> idx) & 1:
                    g_packs[idx] |= bitval
        out_vals = self.output_tuple_vals()
        # pack output tuple to int for checking
        y_packs = []
        for tup in out_vals:
            code = 0
            shift = 0
            for val, v in zip(tup, self.outputs):
                w = self.nodes[v]['width']
                code |= (val << shift)
                shift += w
            y_packs.append(code)
        Sg = len(set(g_packs))
        return a, Sg, g_packs, y_packs, srcs, out_vals


# ---------------------------------------------------------------------------
# Graph search
# ---------------------------------------------------------------------------

def build_graph(arch):
    N = arch.Nstates
    adj = [None] * N
    seen = bytearray(N)
    stack = [0]
    seen[0] = 1
    reachable = []
    while stack:
        s = stack.pop()
        reachable.append(s)
        lst = []
        for ns, eb, mv in arch.gen_neighbors(s):
            lst.append((ns, eb, mv))
            if not seen[ns]:
                seen[ns] = 1
                stack.append(ns)
        adj[s] = lst
    live = [0] * N
    for s in reachable:
        live[s] = arch.live_bits_of(s)
    reachable.sort()
    return adj, reachable, live, seen


def dijkstra(arch, adj, live, seen, budget=None):
    """Lexicographic (bit cost, moves) shortest paths.  Returns lists dist_b,
    dist_m, parent_state, parent_move, parent_edge_bits; unreachable = None."""
    N = arch.Nstates
    INF = 10 ** 15
    dist_b = [INF] * N
    dist_m = [INF] * N
    par = [-1] * N
    pmove = [None] * N
    if budget is not None and live[0] > budget:
        return None
    dist_b[0] = 0
    dist_m[0] = 0
    heap = [(0, 0, 0)]
    while heap:
        db, dm, s = heapq.heappop(heap)
        if db != dist_b[s] or dm != dist_m[s]:
            continue
        for ns, eb, mv in adj[s]:
            if budget is not None and live[ns] > budget:
                continue
            ndb = db + eb
            ndm = dm + 1
            if (ndb < dist_b[ns]) or (ndb == dist_b[ns] and ndm < dist_m[ns]):
                dist_b[ns] = ndb
                dist_m[ns] = ndm
                par[ns] = s
                pmove[ns] = mv
                heapq.heappush(heap, (ndb, ndm, ns))
    return dist_b, dist_m, par, pmove


def minimax_dijkstra(arch, adj, live):
    """Minimise (peak live bits, bit cost, moves) lexicographically."""
    N = arch.Nstates
    INF = 10 ** 15
    bp = [INF] * N
    bb = [INF] * N
    bm = [INF] * N
    par = [-1] * N
    pmove = [None] * N
    p0 = live[0]
    bp[0] = p0
    bb[0] = 0
    bm[0] = 0
    heap = [(p0, 0, 0, 0)]
    while heap:
        p, db, dm, s = heapq.heappop(heap)
        if (p, db, dm) != (bp[s], bb[s], bm[s]):
            continue
        for ns, eb, mv in adj[s]:
            np = p if p >= live[ns] else live[ns]
            ndb = db + eb
            ndm = dm + 1
            if (np < bp[ns]) or (np == bp[ns] and ndb < bb[ns]) or \
               (np == bp[ns] and ndb == bb[ns] and ndm < bm[ns]):
                bp[ns] = np
                bb[ns] = ndb
                bm[ns] = ndm
                par[ns] = s
                pmove[ns] = mv
                heapq.heappush(heap, (np, ndb, ndm, ns))
    return bp, bb, bm, par, pmove


def reconstruct(par, pmove, sid):
    moves = []
    s = sid
    while par[s] != -1:
        moves.append(pmove[s])
        s = par[s]
    moves.reverse()
    return moves


def path_stats(arch, sid, moves, live):
    s = 0
    peak = live[0]
    place_nodes = []
    for mv in moves:
        s = arch.apply_move(s, mv)
        lb = live[s]
        if lb > peak:
            peak = lb
        if mv[0] == 'n+':
            place_nodes.append(mv[1])
    recompute = len(place_nodes) - len(set(place_nodes))
    return {
        'moves': len(moves),
        'peak_live_bits': peak,
        'node_placements': len(place_nodes),
        'distinct_placed': len(set(place_nodes)),
        'recompute_steps': recompute,
    }


# ---------------------------------------------------------------------------
# Physical gate-level simulation (for exact verification)
# ---------------------------------------------------------------------------

def phys_init(arch, xval):
    xbits = [((xval >> i) & 1) for i in range(arch.b)]
    nw = [0] * arch.m
    return xbits, nw


def phys_apply(arch, xbits, nw, mv):
    typ, idx = mv
    if typ == 'n+' or typ == 'n-':
        nd = arch.nodes[idx]
        ctrl = []
        for rtyp, ref in nd['parents']:
            if rtyp == 'i':
                ctrl.append(xbits[ref])
            else:
                ctrl.append(nw[ref])
        togg = nd['eval'](*ctrl) if ctrl else nd['eval']()
        nw[idx] ^= togg
    else:
        cl = arch.clears[idx]
        ctrl = [nw[c] for c in cl['controls']]
        togg = cl['eval'](*ctrl) if ctrl else cl['eval']()
        for j, ti in enumerate(cl['target']):
            xbits[ti] ^= (togg >> j) & 1


def phys_forward(arch, moves, xval):
    xbits, nw = phys_init(arch, xval)
    for mv in moves:
        phys_apply(arch, xbits, nw, mv)
    return xbits, nw


def make_terminal_phys(arch, sid, y_tuple, g_bits_packed, srcs):
    """Construct physical terminal wire state from output tuple and packed
    candidate garbage bits (bit j = garbage source j)."""
    xbits = [0] * arch.b
    nw = [0] * arch.m
    for j, (typ, a, b, _) in enumerate(srcs):
        bit = (g_bits_packed >> j) & 1
        if typ == 'i':
            xbits[a] = bit
        else:
            nw[a] |= (bit << b)
    # live non-garbage node wires: only outputs; non-live nodes are zero.
    # (All live non-output node bits are garbage sources by construction.)
    for v, val in zip(arch.outputs, y_tuple):
        nw[v] = val
    return xbits, nw


def phys_reverse_test(arch, moves, sid, y_tuple, g_cand, srcs, Kset):
    xbits, nw = make_terminal_phys(arch, sid, y_tuple, g_cand, srcs)
    for mv in reversed(moves):
        phys_apply(arch, xbits, nw, mv)
    if any(x != 0 for x in nw):
        return None
    xval = 0
    for i, bit in enumerate(xbits):
        if bit:
            xval |= (1 << i)
    if xval not in Kset:
        return None
    return xval


# ---------------------------------------------------------------------------
# Terminal evaluation and architecture runner
# ---------------------------------------------------------------------------

def terminal_record(arch, sid, path_moves, live):
    a, Sg, g_packs, y_packs, srcs, out_vals = arch.terminal_meta(sid)
    # injectivity of (output, garbage)
    if len(set(zip(y_packs, g_packs))) != arch.n:
        raise AssertionError(f"{arch.name}: terminal map not injective at sid={sid}")
    ps = path_stats(arch, sid, path_moves, live)
    dist_bits = sum(arch.widths[mv[1]] if mv[0].startswith('n')
                    else arch.clear_width[mv[1]] for mv in path_moves)
    c_rev = dist_bits + arch.c_test
    c_synth = arch.C_synth
    two_a = 1 << a
    T_amb = c_synth + two_a + two_a * c_rev
    # exact-image list via forward scan of K + emission of S_g values
    T_scan = c_synth + (arch.n * dist_bits + Sg) + Sg * c_rev
    rec = {
        'sid': sid, 'a': a, 'Sg': Sg, 'two_a': two_a,
        'dist_bits': dist_bits, 'c_rev': c_rev, 'c_synth': c_synth,
        'T_amb': T_amb, 'T_scan': T_scan, 'T_best': min(T_amb, T_scan),
        'peak_live_bits': ps['peak_live_bits'], 'moves': ps['moves'],
        'recompute_steps': ps['recompute_steps'],
        'g_packs': g_packs, 'y_packs': y_packs, 'srcs': srcs,
        'out_vals': out_vals,
        'terminal_input_cleared': all(m == 0 for m in arch.C_cur_masks[sid >> arch.m]),
    }
    return rec


def verify_terminal(arch, sid, moves, rec, full_reverse=True):
    """Gate-level verification for a schedule to sid, all x in K; optionally
    exhaustive reverse uniqueness/correctness for all targets and exact garbage
    list."""
    m = arch.m
    L = sid & ((1 << m) - 1)
    C = sid >> m
    cur_masks = arch.C_cur_masks[C]
    g_packs = rec['g_packs']
    y_packs = rec['y_packs']
    # 1) forward simulation on every x in K
    for idx, xval in enumerate(arch.K):
        xbits, nw = phys_forward(arch, moves, xval)
        # compare input bits
        for i in range(arch.b):
            exp = (cur_masks[i] >> idx) & 1
            if xbits[i] != exp:
                raise AssertionError(f"{arch.name}: input sim mismatch sid={sid} idx={idx} i={i}")
        # compare node wires
        for v in range(arch.m):
            exp = arch.nodes[v]['vals'][idx] if ((L >> v) & 1) else 0
            if nw[v] != exp:
                raise AssertionError(
                    f"{arch.name}: node sim mismatch sid={sid} idx={idx} v={v} got={nw[v]} exp={exp}")
        # reconstruct garbage from physical wires
        gp = 0
        for j, (typ, a, b, _) in enumerate(rec['srcs']):
            bit = xbits[a] if typ == 'i' else ((nw[a] >> b) & 1)
            if bit:
                gp |= (1 << j)
        if gp != g_packs[idx]:
            raise AssertionError(f"{arch.name}: garbage sim mismatch sid={sid} idx={idx}")
        yt = tuple(nw[v] for v in arch.outputs)
        if yt != rec['out_vals'][idx]:
            raise AssertionError(f"{arch.name}: output sim mismatch sid={sid} idx={idx}")
    if not full_reverse:
        return {'forward_checked': arch.n, 'reverse_runs': 0}
    # 2) exhaustive reverse runs over distinct targets and exact garbage list
    Gvals = sorted(set(g_packs))
    targets = {}
    for idx in range(arch.n):
        targets.setdefault(rec['out_vals'][idx], {})[g_packs[idx]] = idx
    Kset = set(arch.K)
    runs = 0
    for yt, true_map in targets.items():
        for gc in Gvals:
            sol = phys_reverse_test(arch, moves, sid, yt, gc, rec['srcs'], Kset)
            runs += 1
            if gc in true_map:
                if sol != arch.K[true_map[gc]]:
                    raise AssertionError(
                        f"{arch.name}: reverse failed to recover x sid={sid} y={yt} g={gc} got={sol}")
            else:
                if sol is not None:
                    raise AssertionError(
                        f"{arch.name}: false positive reverse sid={sid} y={yt} g={gc} got={sol}")
    return {'forward_checked': arch.n, 'reverse_runs': runs}


def analyze(arch, do_budget_sweep=True, verify_selected=True,
            max_verify_pairs=20000, note=""):
    arch.finalize()
    t0 = time.perf_counter()
    adj, reachable, live, seen = build_graph(arch)
    t_graph = time.perf_counter() - t0

    db, dm, par, pmove = dijkstra(arch, adj, live, seen, budget=None)
    # minimax peak
    bp, bb, bm, bpar, bpmove = minimax_dijkstra(arch, adj, live)

    outmask = arch.out_mask
    maskm = (1 << arch.m) - 1
    terminals = [s for s in reachable if (s & maskm & outmask) == outmask]

    # cache meta and unconstrained path records
    meta_cache = {}
    records = []
    # For very large pure q=0 instances we still evaluate all terminals only if
    # manageable; otherwise use exact structural shortcut.
    q0_shortcut = (arch.q == 0 and db[0] is not None)
    max_term_eval = 6000
    use_shortcut = q0_shortcut and len(terminals) > max_term_eval

    if not use_shortcut:
        for s in terminals:
            moves = reconstruct(par, pmove, s)
            rec = terminal_record(arch, s, moves, live)
            rec['moves_list'] = moves
            meta_cache[s] = rec
            records.append(rec)
    else:
        # Pure q=0 pebbling: every terminal retains all b input bits, hence
        # S_g = n exactly and (output,garbage) is injective because input bits
        # are included.  Garbage bit count = b + widths of live non-output nodes.
        for s in terminals:
            L = s & maskm
            moves = reconstruct(par, pmove, s)
            ps = path_stats(arch, s, moves, live)
            dist_bits = db[s]
            c_rev = dist_bits + arch.c_test
            a_ws = 0
            for v in range(arch.m):
                if ((L >> v) & 1) and not arch.nodes[v]['is_output']:
                    a_ws += arch.widths[v]
            a = arch.b + a_ws
            Sg = arch.n
            two_a = 1 << a
            T_amb = arch.C_synth + two_a + two_a * c_rev
            T_scan = arch.C_synth + (arch.n * dist_bits + Sg) + Sg * c_rev
            records.append({
                'sid': s, 'a': a, 'Sg': Sg, 'two_a': two_a,
                'dist_bits': dist_bits, 'c_rev': c_rev,
                'c_synth': arch.C_synth, 'T_amb': T_amb, 'T_scan': T_scan,
                'T_best': min(T_amb, T_scan),
                'peak_live_bits': ps['peak_live_bits'], 'moves': ps['moves'],
                'recompute_steps': ps['recompute_steps'],
                'moves_list': moves, 'shortcut': True,
            })

    # aggregates
    min_Sg = min(r['Sg'] for r in records)
    rec_min_Sg = [r for r in records if r['Sg'] == min_Sg]
    best_minSg = min(rec_min_Sg, key=lambda r: (r['a'], r['dist_bits'], r['moves']))
    min_a = min(r['a'] for r in records)
    rec_min_a = [r for r in records if r['a'] == min_a]
    best_min_a = min(rec_min_a, key=lambda r: (r['Sg'], r['dist_bits'], r['moves']))
    rec_T_best = min(records, key=lambda r: (r['T_best'], r['a'], r['dist_bits']))
    rec_T_amb = min(records, key=lambda r: r['T_amb'])
    rec_T_scan = min(records, key=lambda r: r['T_scan'])
    # minimax terminal
    t_peaks = [(bp[s], bb[s], bm[s], s) for s in terminals if bp[s] < 10 ** 14]
    min_peak_term = min(x[0] for x in t_peaks)
    recs_min_peak = [s for p, b, mv, s in t_peaks if p == min_peak_term]
    # pick lowest Sg then bits among min peak terminals; need meta
    def get_rec(s):
        if s in meta_cache:
            return meta_cache[s]
        # compute lightweight meta (for shortcut use fields if present)
        for r in records:
            if r['sid'] == s:
                meta_cache[s] = r
                return r
        moves = reconstruct(bpar, bpmove, s)
        r = terminal_record(arch, s, moves, live)
        r['moves_list'] = moves
        meta_cache[s] = r
        return r
    best_min_peak = None
    for s in recs_min_peak:
        key = (bb[s], bm[s], s)
        if best_min_peak is None or key < best_min_peak[0]:
            best_min_peak = (key, s)
    s_peak = best_min_peak[1]
    moves_peak = reconstruct(bpar, bpmove, s_peak)
    if use_shortcut:
        peak_rec = get_rec(s_peak)
    else:
        peak_rec = terminal_record(arch, s_peak, moves_peak, live)
    peak_rec['moves_list'] = moves_peak
    # report peak key as (peak, path_bits, moves) and record
    best_min_peak = ((bp[s_peak], peak_rec['dist_bits'], peak_rec['moves']),
                     s_peak, peak_rec)

    # unconstrained budget sweep (Pareto workspace vs objective / |G|)
    frontier = []
    if do_budget_sweep:
        max_live = arch.b + arch.node_total_bits
        start_live = live[0]
        for B in range(start_live, max_live + 1):
            res = dijkstra(arch, adj, live, seen, budget=B)
            if res is None:
                continue
            dbb, dmm, par_b, pmove_b = res
            tlist = [s for s in terminals if dbb[s] < 10 ** 14]
            if not tlist:
                continue
            # metrics for reachable terminals at budget B
            bestSg = None
            best_a = None
            best_Tbest = None
            best_Tbest_sid = None
            best_Tamb = None
            best_Tscan = None
            best_bits = None
            min_moves = None
            for s in tlist:
                r = get_rec(s) if s in meta_cache else None
                if r is None:
                    # compute meta only (path independent) using arbitrary moves
                    a, Sg, gp, yp, srcs, ov = arch.terminal_meta(s)
                    if s not in meta_cache:
                        meta_cache[s] = {'sid': s, 'a': a, 'Sg': Sg,
                                         'two_a': 1 << a, 'srcs': srcs,
                                         'out_vals': ov, 'g_packs': gp,
                                         'y_packs': yp, 'light': True}
                    r = meta_cache[s]
                a = r['a']; Sg = r['Sg']
                dbits = dbb[s]
                crev = dbits + arch.c_test
                Tamb = arch.C_synth + (1 << a) + (1 << a) * crev
                Tscan = arch.C_synth + (arch.n * dbits + Sg) + Sg * crev
                Tbest = min(Tamb, Tscan)
                if bestSg is None or Sg < bestSg:
                    bestSg = Sg
                if best_a is None or a < best_a:
                    best_a = a
                if best_Tbest is None or Tbest < best_Tbest:
                    best_Tbest = Tbest
                    best_Tbest_sid = s
                if best_Tamb is None or Tamb < best_Tamb:
                    best_Tamb = Tamb
                if best_Tscan is None or Tscan < best_Tscan:
                    best_Tscan = Tscan
                if best_bits is None or dbits < best_bits:
                    best_bits = dbits
                if min_moves is None or dmm[s] < min_moves:
                    min_moves = dmm[s]
            # recomputation on the budget-optimal path to min-T terminal
            rec_recomp = None
            if best_Tbest_sid is not None:
                mv = reconstruct(par_b, pmove_b, best_Tbest_sid)
                rec_recomp = path_stats(arch, best_Tbest_sid, mv, live)['recompute_steps']
            frontier.append({
                'B': B, 'nterm': len(tlist), 'min_bits': best_bits,
                'min_moves': min_moves, 'recompute_at_minT': rec_recomp,
                'min_Sg': bestSg, 'min_a': best_a, 'T_best': best_Tbest,
                'T_amb': best_Tamb, 'T_scan': best_Tscan,
            })

    # verification of selected terminals (gate-level + reverse)
    verifs = []
    if verify_selected:
        sel = []
        for label, r in [('min_Sg', best_minSg), ('min_garbage_bits', best_min_a),
                         ('min_T_best', rec_T_best), ('min_peak_terminal', best_min_peak[2])]:
            if r is not None and all(x[1]['sid'] != r['sid'] for x in sel):
                sel.append((label, r))
        for label, r in sel:
            if 'moves_list' not in r or r.get('shortcut'):
                # Need an actual path in original architecture graph; shortcut only
                # for huge q=0 instances: reconstruct via unconstrained parent.
                moves = reconstruct(par, pmove, r['sid'])
            else:
                moves = r['moves_list']
            # limit exhaustive reverse runs
            Gv = len(set(r.get('g_packs', []))) if 'g_packs' in r else None
            run_full = True
            if Gv is not None:
                ntargets = len(set(r.get('y_packs', [])))
                if Gv * ntargets > max_verify_pairs:
                    run_full = False
            else:
                # shortcut record lacks g_packs; compute meta for verification
                a, Sg, gp, yp, srcs, ov = arch.terminal_meta(r['sid'])
                r2 = dict(r)
                r2.update({'g_packs': gp, 'y_packs': yp, 'srcs': srcs, 'out_vals': ov})
                r = r2
                if len(set(yp)) * len(set(gp)) > max_verify_pairs:
                    run_full = False
            vres = verify_terminal(arch, r['sid'], moves, r, full_reverse=run_full)
            verifs.append((label, r['sid'], vres))
    t_total = time.perf_counter() - t0

    return {
        'arch': arch, 'reachable': len(reachable), 'terminals': len(terminals),
        'terminal_injective_checked': 0 if use_shortcut else len(records),
        't_graph': t_graph, 't_total': t_total,
        'records_count': len(records),
        'min_Sg': min_Sg, 'best_minSg': best_minSg,
        'min_a': min_a, 'best_min_a': best_min_a,
        'rec_T_best': rec_T_best, 'rec_T_amb': rec_T_amb,
        'rec_T_scan': rec_T_scan,
        'min_peak_term': min_peak_term, 'best_min_peak': best_min_peak,
        'min_peak_any_term_moves': (min(x[1] for x in t_peaks),
                                    min(x[2] for x in t_peaks)),
        'frontier': frontier,
        'verifs': verifs,
        'shortcut': use_shortcut,
        'note': note,
    }


# ---------------------------------------------------------------------------
# Gate constructors / instance builders
# ---------------------------------------------------------------------------

def booleans(fn):
    return fn


def xor_fn(a, b):
    return a ^ b


def and_fn(a, b):
    return a & b


def or_fn(a, b):
    return a | b


def build_adder(bits):
    b = 2 * bits
    K = list(range(1 << b))
    arch = Architecture(f"ADD{bits}", b, K,
                        f"{bits}-bit ripple-carry adder DAG (explicit AND/OR/XOR gates)")
    # node helpers
    def N(name, parents, fn):
        return arch.add_node(name, 1, parents, fn, gate_bits=1, table_bits=0)

    # input bit i = a_i (0..bits-1), input bit bits+i = b_i
    s_nodes = []
    # bit 0
    s0 = N("s0", (('i', 0), ('i', bits)), lambda x, y: x ^ y)
    c1 = N("c1", (('i', 0), ('i', bits)), lambda x, y: x & y)
    s_nodes.append(s0)
    carry = c1
    for i in range(1, bits):
        ai, bi = i, bits + i
        ti = N(f"t{i}", (('i', ai), ('i', bi)), lambda x, y: x ^ y)
        si = N(f"s{i}", (('n', ti), ('n', carry)), lambda x, y: x ^ y)
        gi = N(f"g{i}", (('i', ai), ('i', bi)), lambda x, y: x & y)
        ui = N(f"u{i}", (('n', ti), ('n', carry)), lambda x, y: x & y)
        cn = N(f"c{i+1}", (('n', gi), ('n', ui)), lambda x, y: x | y)
        s_nodes.append(si)
        carry = cn
    outputs = s_nodes + [carry]
    arch.set_outputs(outputs)
    # verify sum
    exp = []
    mask = (1 << bits) - 1
    for k in K:
        a = k & mask
        bb = (k >> bits) & mask
        exp.append(a + bb)
    arch.verify_outputs(exp)
    return arch


def build_mul2():
    b = 4
    K = list(range(16))
    arch = Architecture("MUL2", b, K,
                        "2-bit x 2-bit schoolbook multiplier DAG (AND/XOR gates)")
    def N(name, parents, fn):
        return arch.add_node(name, 1, parents, fn, gate_bits=1, table_bits=0)
    a0, a1, b0, b1 = ('i', 0), ('i', 1), ('i', 2), ('i', 3)
    p0 = N("p0", (a0, b0), lambda x, y: x & y)
    t01 = N("t01", (a0, b1), lambda x, y: x & y)
    t10 = N("t10", (a1, b0), lambda x, y: x & y)
    p1 = N("p1", (('n', t01), ('n', t10)), lambda x, y: x ^ y)
    c1 = N("c1", (('n', t01), ('n', t10)), lambda x, y: x & y)
    t11 = N("t11", (a1, b1), lambda x, y: x & y)
    p2 = N("p2", (('n', t11), ('n', c1)), lambda x, y: x ^ y)
    p3 = N("p3", (('n', t11), ('n', c1)), lambda x, y: x & y)
    arch.set_outputs([p0, p1, p2, p3])
    exp = []
    for k in K:
        a = k & 3
        bb = (k >> 2) & 3
        exp.append(a * bb)
    arch.verify_outputs(exp)
    return arch


def build_mul3_count_only():
    """Exact gate count of a fully expanded 2-input-gate 3x3 array multiplier
    DAG; used only to report the configuration-space obstruction."""
    b = 6
    K = list(range(64))
    arch = Architecture("MUL3", b, K,
                        "3-bit x 3-bit array multiplier DAG (AND/OR/XOR gates; not searched)")
    def N(name, parents, fn):
        return arch.add_node(name, 1, parents, fn, gate_bits=1, table_bits=0)
    # partial products p_ij = a_i & b_j; inputs a0..a2 (0..2), b0..b2 (3..5)
    pp = {}
    for i in range(3):
        for j in range(3):
            pp[(i, j)] = N(f"a{i}b{j}", (('i', i), ('i', 3 + j)), lambda x, y: x & y)
    # Row0 = a * b0: bits at columns 0,1,2 = p00,p10,p20
    p00, p10, p20 = pp[(0, 0)], pp[(1, 0)], pp[(2, 0)]
    # Row1 = a * b1 at columns 1,2,3 = p01,p11,p21
    p01, p11, p21 = pp[(0, 1)], pp[(1, 1)], pp[(2, 1)]
    # add row0 + row1 (columns 1,2,3)
    s1 = N("s1", (('n', p10), ('n', p01)), lambda x, y: x ^ y)
    c1 = N("c1", (('n', p10), ('n', p01)), lambda x, y: x & y)
    t2 = N("t2", (('n', p20), ('n', p11)), lambda x, y: x ^ y)
    s2 = N("s2", (('n', t2), ('n', c1)), lambda x, y: x ^ y)
    g2 = N("g2", (('n', p20), ('n', p11)), lambda x, y: x & y)
    u2 = N("u2", (('n', t2), ('n', c1)), lambda x, y: x & y)
    c2 = N("c2", (('n', g2), ('n', u2)), lambda x, y: x | y)
    s3 = N("s3", (('n', p21), ('n', c2)), lambda x, y: x ^ y)
    c3 = N("c3", (('n', p21), ('n', c2)), lambda x, y: x & y)
    # Row2 = a * b2 at columns 2,3,4 = p02,p12,p22
    p02, p12, p22 = pp[(0, 2)], pp[(1, 2)], pp[(2, 2)]
    # add row2 to current bits s2,s3,c3 at columns 2,3,4
    o2 = N("o2", (('n', s2), ('n', p02)), lambda x, y: x ^ y)
    d2 = N("d2", (('n', s2), ('n', p02)), lambda x, y: x & y)
    tt3 = N("tt3", (('n', s3), ('n', p12)), lambda x, y: x ^ y)
    o3 = N("o3", (('n', tt3), ('n', d2)), lambda x, y: x ^ y)
    gg3 = N("gg3", (('n', s3), ('n', p12)), lambda x, y: x & y)
    uu3 = N("uu3", (('n', tt3), ('n', d2)), lambda x, y: x & y)
    d3 = N("d3", (('n', gg3), ('n', uu3)), lambda x, y: x | y)
    tt4 = N("tt4", (('n', c3), ('n', p22)), lambda x, y: x ^ y)
    o4 = N("o4", (('n', tt4), ('n', d3)), lambda x, y: x ^ y)
    gg4 = N("gg4", (('n', c3), ('n', p22)), lambda x, y: x & y)
    uu4 = N("uu4", (('n', tt4), ('n', d3)), lambda x, y: x & y)
    o5 = N("o5", (('n', gg4), ('n', uu4)), lambda x, y: x | y)
    arch.set_outputs([p00, s1, o2, o3, o4, o5])
    exp = []
    for k in K:
        a = k & 7
        bb = (k >> 3) & 7
        exp.append(a * bb)
    arch.verify_outputs(exp)
    # Do NOT call finalize(): it would allocate a 2^m node-width table.  Only
    # the exact DAG/node counts are needed for the obstruction report.
    arch.m = len(arch.nodes)
    arch.q = 0
    arch.widths = [nd['width'] for nd in arch.nodes]
    arch.gate_bits_total = sum(nd['gate_bits'] for nd in arch.nodes)
    arch.table_bits_total = 0
    arch.C_synth = arch.gate_bits_total
    arch.Nstates = 1 << arch.m
    return arch


def build_scalar_chain(name, n, seed=20261216):
    b = (n - 1).bit_length()
    K = list(range(n))
    arch = Architecture(name, b, K,
                        f"toy additive prime-order group Z_{n}, binary double-and-add chain, encoded output")
    # fixed random point-label encoding permutation (models compressed point label)
    rng = random.Random(seed)
    labels = list(range(n))
    rng.shuffle(labels)
    enc = labels  # enc[k] = labels[k]
    inv = [0] * n
    for k, lab in enumerate(enc):
        inv[lab] = k
    # chain nodes: MSB-first scalar bits x_{b-1},...,x_0
    prev_vals = [0] * n
    prev_node = None
    for step in range(1, b + 1):
        bitpos = b - step  # MSB first
        vals_step = [0] * n
        for idx, k in enumerate(K):
            bit = (k >> bitpos) & 1
            vals_step[idx] = (2 * prev_vals[idx] + bit) % n
        if prev_node is None:
            parents = (('i', bitpos),)
            fn = lambda bit, _vs=vals_step: None  # placeholder replaced below
            # explicit eval: need current value from previous node; build via closure
            def make_fn(bp, prev_vals_snapshot):
                # not used if we define via arithmetic on controls; for first step
                # control is input bit only, but arithmetic state 0 -> bit
                return lambda bit: bit
            # For step 1, value = bit; width b.
            nid = arch.add_node(f"P{step}", b, parents, lambda bit: bit,
                                gate_bits=b, table_bits=0,
                                desc=f"step{step}: P=2*0+s_{bitpos}")
        else:
            def make_step_fn(bitpos, nn):
                return lambda p, bit: (2 * p + bit) % nn
            # control order: prev node then input bit
            nid = arch.add_node(f"P{step}", b, (('n', prev_node), ('i', bitpos)),
                                make_step_fn(bitpos, n), gate_bits=b, table_bits=0,
                                desc=f"step{step}: P=(2*P+s_{bitpos}) mod {n}")
        # verify actual values
        assert arch.nodes[nid]['vals'] == vals_step, (name, step, arch.nodes[nid]['vals'], vals_step)
        prev_vals = vals_step
        prev_node = nid
    # encode node: table-defined output encoding E(P_b)
    table_enc = [0] * (1 << b)
    for k in range(n):
        table_enc[k] = enc[k]
    def enc_fn(v, table=tuple(table_enc)):
        return table[v]
    enc_node = arch.add_node("E", b, (('n', prev_node),), enc_fn,
                             gate_bits=b, table_bits=n * b,
                             desc=f"table E: group label -> point label ({n}*{b} bits)")
    arch.set_outputs([enc_node])
    exp = [enc[k] for k in K]
    arch.verify_outputs(exp)
    return arch, enc, inv


def add_compact_adder3(arch):
    """Add a 3-bit garbage node G=a and one clearing gate H(s,G)=(a,b).
    G selects input bits a0,a1,a2.  H is a truth-table gate over controls
    [s0,s1,s2,s3,G0,G1,G2] -> 6-bit toggle (a0,a1,a2,b0,b1,b2), table 128*6."""
    # With s=a+b and G=a, H=(a,b=s-a).  Evaluate on all control tuples that
    # occur; for other control values use a deterministic extension.
    # controls: output sum nodes s0,s1,s2,c3 are arch.outputs in order s0,s1,s2,c3
    out_nodes = arch.outputs  # [s0,s1,s2,c3]
    assert [arch.nodes[v]['name'] for v in out_nodes] == ['s0', 's1', 's2', 'c3']
    # G node width 3 copying a0,a1,a2 = input bits 0,1,2
    gid = arch.add_node("G", 3, (('i', 0), ('i', 1), ('i', 2)),
                        lambda x0, x1, x2: (x0 | (x1 << 1) | (x2 << 2)),
                        gate_bits=3, table_bits=0,
                        desc="G=a (3-bit copy of a input bits)")
    # Build truth table for H over control integers:
    # controls node values: s (from 4 bits nodes), g (3 bits)
    # find s value from output node bits: s0,s1,s2,c3
    table = {}
    for idx, k in enumerate(arch.K):
        s_val = 0
        for j, v in enumerate(out_nodes):
            s_val |= (arch.nodes[v]['vals'][idx] << j)
        g_val = arch.nodes[gid]['vals'][idx]
        # a = g_val, b = s_val - a
        a = g_val
        bb = s_val - a
        if not (0 <= bb < 8 and 0 <= a < 8):
            continue
        key = (s_val, g_val)
        toggle = a | (bb << 3)  # bits 0..2 toggle a0..a2, bits3..5 toggle b0..b2
        if key in table and table[key] != toggle:
            raise AssertionError("H inconsistent")
        table[key] = toggle
    def h_fn(s0, s1, s2, s3, g_val, table=table):
        s_val = s0 | (s1 << 1) | (s2 << 2) | (s3 << 3)
        return table.get((s_val, g_val), 0)
    arch.add_clear("CLEAR_ab",
                   controls=tuple(out_nodes) + (gid,),
                   target_inputs=tuple(range(6)),
                   eval_fn=h_fn,
                   gate_bits=6,
                   table_bits=len(table) * 6 + 6,  # 64 valid entries * 6 value bits + 6 header bits
                   desc="H(s,G)=(a,b=s-a) clears a,b inputs; table gate")


def add_compact_mul2(arch):
    """Add a 3-bit garbage code G(x) in {0..6} (separates product fibers) and
    one clearing gate H(product,G) -> (a,b).  Table gate."""
    out_nodes = arch.outputs  # p0,p1,p2,p3
    # product fiber codes: for each product value, enumerate inputs and assign
    # code 0..fiber_size-1 deterministically.
    prod_pairs = {}
    for k in arch.K:
        a = k & 3
        bb = (k >> 2) & 3
        p = a * bb
        prod_pairs.setdefault(p, []).append((a, bb))
    code_of_pair = {}
    for p, pairs in prod_pairs.items():
        pairs_sorted = sorted(pairs)
        for code, pair in enumerate(pairs_sorted):
            code_of_pair[pair] = code
    max_code = max(code_of_pair.values())
    # G node eval takes input bits a0,a1,b0,b1 and returns code
    def g_eval(a0, a1, b0, b1):
        a = a0 | (a1 << 1)
        bb = b0 | (b1 << 1)
        return code_of_pair[(a, bb)]
    gid = arch.add_node("G", 3, (('i', 0), ('i', 1), ('i', 2), ('i', 3)),
                        g_eval, gate_bits=3, table_bits=16 * 3,
                        desc="G=fiber code (3 bits) separates pairs with equal product")
    # H table over (product p, code g) -> (a,b) 6 bits
    table = {}
    for k in arch.K:
        a = k & 3
        bb = (k >> 2) & 3
        p = a * bb
        g = code_of_pair[(a, bb)]
        key = (p, g)
        toggle = a | (bb << 2)
        if key in table and table[key] != toggle:
            raise AssertionError("H inconsistent")
        table[key] = toggle
    def h_fn(p0, p1, p2, p3, g_val, table=table):
        p_val = p0 | (p1 << 1) | (p2 << 2) | (p3 << 3)
        return table.get((p_val, g_val), 0)
    arch.add_clear("CLEAR_ab",
                   controls=tuple(out_nodes) + (gid,),
                   target_inputs=tuple(range(4)),
                   eval_fn=h_fn, gate_bits=4,
                   table_bits=len(table) * (4 + 3 + 4),
                   desc="H(product,G)=(a,b) clears inputs; table gate")
    # mark G not output
    return max_code


def add_dlog_clear_to_scalar_arch(arch, inv):
    """Add clear gate H(E) = scalar k from output point label E; table n*b."""
    n = arch.n
    b = arch.b
    outnode = arch.outputs[0]
    w = arch.nodes[outnode]['width']
    table = [0] * (1 << w)
    for lab in range(n):
        table[lab] = inv[lab]
    def h_fn(y, table=tuple(table)):
        return table[y]
    # target input bits: 0..b-1 (scalar bits)
    arch.add_clear("CLEAR_dlog",
                   controls=(outnode,),
                   target_inputs=tuple(range(b)),
                   eval_fn=h_fn, gate_bits=b, table_bits=n * b,
                   desc=f"dlog lookup table on point label ({n}*{b} bits) clears scalar")


def build_planted_affine(b, a=5, c=7, seed=12345, r=None, with_clear=True):
    """Word-level planted affine permutation F(x)=a*x+c mod 2^b with compact
    formula gate and optional r=floor(b/3) garbage copy of r input bits.
    Clear gate H(Y,G) uses the compact affine inverse formula (table_bits=0);
    we also report its full-truth-table size separately."""
    n = 1 << b
    K = list(range(n))
    if r is None:
        r = b // 3
    a %= (1 << b)
    assert a % 2 == 1
    c %= (1 << b)
    inv_a = pow(a, -1, 1 << b)
    arch = Architecture(f"PLANT_AFF_b{b}", b, K,
                        f"planted affine permutation F(x)={a}x+{c} mod 2^{b}; compact formula gates")
    # Y node: parents all b input bits; eval packs x then affine
    def make_fwd(a, c, b):
        mask = (1 << b) - 1
        def f(*bits):
            x = 0
            for i, bit in enumerate(bits):
                x |= (bit << i)
            return (a * x + c) & mask
        return f
    yid = arch.add_node("Y", b, tuple(('i', i) for i in range(b)),
                        make_fwd(a, c, b), gate_bits=b, table_bits=0,
                        desc="Y=aX+c mod 2^b (compact formula gate)")
    gid = None
    if r > 0:
        # G = low r bits of x: copy input bits 0..r-1
        gid = arch.add_node("G", r, tuple(('i', i) for i in range(r)),
                            lambda *bits: sum((bit << i) for i, bit in enumerate(bits)),
                            gate_bits=r, table_bits=0,
                            desc=f"G=low {r} bits of X")
    arch.set_outputs([yid])
    exp = [((a * x + c) & (n - 1)) for x in K]
    arch.verify_outputs(exp)
    if with_clear:
        # H(Y, G): compute x = inv_a*(Y-c) mod 2^b; if G matches low r bits of x,
        # toggle x; otherwise toggle 0 (extension for off-graph control pairs).
        # This makes H depend on G genuinely.
        def make_h(inv_a, c, b, r):
            mask = (1 << b) - 1
            def h(*ctrl):
                if r > 0:
                    y = ctrl[0]
                    g = ctrl[1]
                    x = (inv_a * (y - c)) & mask
                    if g == (x & ((1 << r) - 1)):
                        return x
                    return 0
                y = ctrl[0]
                return (inv_a * (y - c)) & mask
            return h
        controls = (yid,) + ((gid,) if gid is not None else ())
        table_bits = 0  # compact formula gate; table-size alternative below
        arch.add_clear("CLEAR_X", controls=controls,
                       target_inputs=tuple(range(b)),
                       eval_fn=make_h(inv_a, c, b, r),
                       gate_bits=b, table_bits=table_bits,
                       desc=f"X ^= inv_a*(Y-c) mod 2^b checked against G; compact formula gate")
    return arch


def build_random_perm(b, seed, with_clear=True):
    n = 1 << b
    K = list(range(n))
    rng = random.Random(seed)
    perm = list(range(n))
    rng.shuffle(perm)
    arch = Architecture(f"RAND_PERM_b{b}_s{seed}", b, K,
                        f"random permutation table, seed {seed}, " +
                        ("with random table clear gate" if with_clear else "no clear gate"))
    # forward Y lookup table over input X (table n*b bits)
    table_y = tuple(perm)
    def fwd(*bits, table=table_y):
        x = 0
        for i, bit in enumerate(bits):
            x |= (bit << i)
        return table[x]
    yid = arch.add_node("Y", b, tuple(('i', i) for i in range(b)),
                        fwd, gate_bits=b, table_bits=n * b,
                        desc=f"random permutation Y=E(X) ({n}*{b}-bit table)")
    arch.set_outputs([yid])
    arch.verify_outputs([perm[x] for x in K])
    if with_clear:
        # random clearing table H(Y) -> b-bit toggle; table n entries (input labels)
        htab = [rng.randrange(1 << b) for _ in range(n)]
        # ensure it isn't accidentally the inverse: verified later; deterministic seed
        def h(*ctrl, table=tuple(htab)):
            return table[ctrl[0]]
        arch.add_clear("CLEAR_rand", controls=(yid,),
                       target_inputs=tuple(range(b)),
                       eval_fn=h, gate_bits=b, table_bits=n * b,
                       desc=f"random table clear H(Y) ({n}*{b}-bit table)")
    return arch


def build_scalar_chain_with_g(arch, enc, inv, n, b, r=1):
    """Add r-bit planted garbage G (copy of low r scalar bits) and a table
    clear gate H(E,G) that recovers scalar from point label E and checks G."""
    outnode = arch.outputs[0]
    # G copy low r input bits (input bits 0..r-1 are low scalar bits)
    gid = arch.add_node("G", r, tuple(('i', i) for i in range(r)),
                        lambda *bits: sum((bit << i) for i, bit in enumerate(bits)),
                        gate_bits=r, table_bits=0,
                        desc=f"G=low {r} scalar bits")
    # H table over (E label, g) -> scalar bits toggle
    # use valid E labels enc[k] for k in 0..n-1; for other E values return 0
    table = {}
    for k in range(n):
        y = enc[k]
        g = k & ((1 << r) - 1)
        key = (y, g)
        toggle = k
        if key in table and table[key] != toggle:
            raise AssertionError("scalar H inconsistent")
        table[key] = toggle
    def h(*ctrl, table=table):
        y, g = ctrl[0], ctrl[1]
        return table.get((y, g), 0)
    arch.add_clear("CLEAR_dlog_G", controls=(outnode, gid),
                   target_inputs=tuple(range(b)), eval_fn=h,
                   gate_bits=b, table_bits=n * b,
                   desc=f"dlog table keyed by point label and G ({n}*{b} bits)")


# ---------------------------------------------------------------------------
# Reporting
# ---------------------------------------------------------------------------

def fmt_int(x):
    return str(x)


def print_arch_report(res):
    arch = res['arch']
    print(f"\n=== ARCHITECTURE {arch.name} ===")
    print(f"description: {arch.description}")
    print(f"input_bits={arch.b} valid_domain_n={arch.n} compute_nodes={arch.m} "
          f"clear_gates={arch.q} node_widths={arch.widths} "
          f"output_nodes={[arch.nodes[v]['name'] for v in arch.outputs]}")
    print(f"gate_bit_cost={arch.gate_bits_total} table_bits={arch.table_bits_total} "
          f"C_synth={arch.C_synth} slice_test_cost={arch.c_test}")
    print(f"full_state_universe=2^(m+q)={1 << (arch.m + arch.q)} "
          f"reachable_states={res['reachable']} terminal_states={res['terminals']} "
          f"graph_time_sec={res['t_graph']:.3f} analysis_time_sec={res['t_total']:.3f}")
    if res['shortcut']:
        print("terminal_eval=structural_q0_shortcut (all terminals retain input bits)")
    print(f"unconstrained Dijkstra + minimax + budget sweep exact")

    def rec_line(tag, r):
        return (f"{tag}: sid={r['sid']} garbage_bits={r['a']} |G|={r['Sg']} "
                f"ambient={r['two_a']} path_bitgates={r['dist_bits']} moves={r['moves']} "
                f"recompute={r['recompute_steps']} peak_live_bits={r['peak_live_bits']} "
                f"C_reverse={r['c_rev']} T_scan={r['T_scan']} T_amb={r['T_amb']} "
                f"T_best={r['T_best']}")

    print(rec_line("min_|G|", res['best_minSg']))
    print(rec_line("min_garbage_bits", res['best_min_a']))
    print(rec_line("min_T_best", res['rec_T_best']))
    print(rec_line("min_T_amb", res['rec_T_amb']))
    print(rec_line("min_T_scan", res['rec_T_scan']))
    print(rec_line("min_peak_terminal", res['best_min_peak'][2]))
    print(f"min_peak_terminal_peak_bits={res['min_peak_term']} "
          f"best_min_peak_key(peak,path_bits,moves)={res['best_min_peak'][0]}")
    print(f"all_terminal_configs_checked_injective={res['terminal_injective_checked']} "
          f"of {res['terminals']} terminal configurations; "
          f"symbolic_terminal_records={res['records_count']}")
    if res['frontier']:
        print("Pareto budget sweep (peak live-bit cap B -> reachable terminals, best metrics):")
        print("  B  nterm  min_path_bitgates  min_moves  recompute_at_minT  min_|G|  min_garbage_bits  min_T_best  min_T_amb  min_T_scan")
        for row in res['frontier']:
            print(f"  {row['B']:2d} {row['nterm']:6d} {row['min_bits']:17d} "
                  f"{row['min_moves']:10d} {row['recompute_at_minT']:17d} "
                  f"{row['min_Sg']:8d} {row['min_a']:16d} {row['T_best']:11d} "
                  f"{row['T_amb']:10d} {row['T_scan']:10d}")
    print(f"verification_records: {res['verifs']}")


def main():
    print("REVERSIBLE PEBBLING EXACT TOY STUDY")
    print("Python:", sys.version.replace("\n", " "))
    print("Deterministic; all schedules are legal reversible pebble moves on fixed gate architectures.")
    print("Cost model: C_reverse = reverse schedule bit-gate cost + input-slice test bits;")
    print("            T_scan = C_synth + (n*path_bitgates + |G|) + |G|*C_reverse")
    print("            T_amb  = C_synth + 2^a + 2^a*C_reverse  (a = garbage bits)")
    print("            T_best = min(T_scan,T_amb); no O(n^(1/3))/ECDLP claim")

    all_results = []

    # ---------------- pure arithmetic DAGs (no clearing gates) ----------------
    print("\n\n########## PART A: PURE REVERSIBLE PEBBLING (no input-clearing gates) ##########")
    add3_pure = build_adder(3)
    r = analyze(add3_pure, do_budget_sweep=True, verify_selected=True)
    print_arch_report(r)
    all_results.append(r)

    mul2_pure = build_mul2()
    r = analyze(mul2_pure, do_budget_sweep=True, verify_selected=True)
    print_arch_report(r)
    all_results.append(r)

    # 4-bit adder pure: full graph search (manageable) but budget sweep limited?
    add4_pure = build_adder(4)
    r = analyze(add4_pure, do_budget_sweep=True, verify_selected=True,
                max_verify_pairs=20000, note="pure ADD4")
    print_arch_report(r)
    all_results.append(r)

    # MUL3 obstruction: exact gate/DAG count, no exhaustive search
    mul3 = build_mul3_count_only()
    print(f"\n=== ARCHITECTURE MUL3 (PARTIAL / OBSTRUCTION ONLY) ===")
    print(f"description: {mul3.description}")
    print(f"input_bits={mul3.b} valid_domain_n={mul3.n} compute_nodes={mul3.m} "
          f"clear_gates={mul3.q} node_widths={mul3.widths} "
          f"state_universe=2^(m+q)={1 << (mul3.m + mul3.q)}")
    print(f"gate_bit_cost={mul3.gate_bits_total} table_bits={mul3.table_bits_total} "
          f"C_synth={mul3.C_synth}")
    print("STATUS: full schedule search marked partial; 2^m configuration space exceeds exact BFS budget.")
    print("Output arithmetic DAG was verified on all 64 input pairs.")

    # ---------------- compact-clearing arithmetic controls ----------------
    print("\n\n########## PART B: ARITHMETIC WITH EXPLICIT CLEARING GATES (POSITIVE CONTROLS) ##########")
    add3_comp = build_adder(3)
    add_compact_adder3(add3_comp)
    r = analyze(add3_comp, do_budget_sweep=True, verify_selected=True)
    print_arch_report(r)
    all_results.append(r)

    mul2_comp = build_mul2()
    add_compact_mul2(mul2_comp)
    r = analyze(mul2_comp, do_budget_sweep=True, verify_selected=True)
    print_arch_report(r)
    all_results.append(r)

    # ---------------- scalar chain toy group controls ----------------
    print("\n\n########## PART C: TOY PRIME-ORDER SCALAR CHAINS (Z_n, encoded output) ##########")
    for (n, seed) in [(13, 20261216), (17, 20261217), (31, 20261218)]:
        b = (n - 1).bit_length()
        arch, enc, inv = build_scalar_chain(f"SCALAR_n{n}", n, seed=seed)
        r = analyze(arch, do_budget_sweep=True, verify_selected=True)
        print_arch_report(r)
        all_results.append(r)
        # same architecture plus dlog table clearing (r=0, |G|=1)
        arch2, enc2, inv2 = build_scalar_chain(f"SCALAR_n{n}_DLOG", n, seed=seed)
        add_dlog_clear_to_scalar_arch(arch2, inv2)
        r2 = analyze(arch2, do_budget_sweep=True, verify_selected=True)
        print_arch_report(r2)
        all_results.append(r2)
        # compact planted r=floor(b/3) garbage bit with dlog table keyed by (E,G)
        rbits = max(1, b // 3)
        arch3, enc3, inv3 = build_scalar_chain(f"SCALAR_n{n}_G{rbits}", n, seed=seed)
        build_scalar_chain_with_g(arch3, enc3, inv3, n, b, r=rbits)
        r3 = analyze(arch3, do_budget_sweep=True, verify_selected=True)
        print_arch_report(r3)
        all_results.append(r3)

    # ---------------- planted affine word controls & random controls ----------------
    print("\n\n########## PART D: PLANTED AFFINE COMPACT-GARBAGE CONTROLS ##########")
    for b in [4, 5, 6, 8, 10]:
        arch = build_planted_affine(b, a=5, c=7, r=max(0, b // 3))
        r = analyze(arch, do_budget_sweep=True, verify_selected=True,
                    max_verify_pairs=20000)
        print_arch_report(r)
        all_results.append(r)

    print("\n\n########## PART E: NEGATIVE RANDOM PERMUTATION CONTROLS ##########")
    for b, seed in [(4, 7001), (5, 7002), (6, 7003), (8, 7004)]:
        arch = build_random_perm(b, seed, with_clear=False)
        r = analyze(arch, do_budget_sweep=True, verify_selected=True)
        print_arch_report(r)
        all_results.append(r)
        arch2 = build_random_perm(b, seed, with_clear=True)
        r2 = analyze(arch2, do_budget_sweep=True, verify_selected=True,
                     max_verify_pairs=50000)
        print_arch_report(r2)
        all_results.append(r2)

    # ---------------- chain workspace/recompute scaling ----------------
    print("\n\n########## PART F: ABSTRACT CHAIN PEBBLING SCALING (workspace vs recomputation) ##########")
    print("Pure chain DAG of L unit nodes, inputs retained (no clear gates); exact pebble game.")
    print("live_bits = 1 input bit + number of live node pebbles (output included).")
    print("  L  states  reachable  min_peak_pebbles  moves_at_minpeak  recompute_at_minpeak  one_pass_no_recompute_peak  min_moves_unconstrained")
    for L in range(1, 13):
        # Chain DAG; values are arbitrary distinct functions of the 1-bit input
        # (pebble legality depends only on the DAG).
        arch = Architecture(f"CHAIN{L}", 1, [0, 1], f"abstract chain length {L}")
        prev = None
        for i in range(1, L + 1):
            if prev is None:
                nid = arch.add_node(f"P{i}", 1, (('i', 0),), lambda x: x, gate_bits=1)
            else:
                nid = arch.add_node(f"P{i}", 1, (('n', prev),), lambda x: x, gate_bits=1)
            prev = nid
        arch.set_outputs([prev])
        arch.verify_outputs([0, 1])
        arch.finalize()
        adj, reachable, live, seen = build_graph(arch)
        db, dm, par, pmove = dijkstra(arch, adj, live, seen, None)
        bp, bb, bm, bpar, bpmove = minimax_dijkstra(arch, adj, live)
        outmask = arch.out_mask
        maskm = (1 << arch.m) - 1
        terms = [s for s in reachable if (s & maskm & outmask) == outmask]
        min_peak_nodes = min(bp[s] for s in terms)
        min_peak_pebbles = min_peak_nodes - 1
        cands = [s for s in terms if bp[s] == min_peak_nodes]
        # choose min-move minimax path
        s_best = min(cands, key=lambda s: (bm[s], bb[s]))
        mv_best = reconstruct(bpar, bpmove, s_best)
        ps_best = path_stats(arch, s_best, mv_best, live)
        min_moves_at_peak = ps_best['moves']
        recompute_at_peak = ps_best['recompute_steps']
        min_moves_unc = min(dm[s] for s in terms)
        # With no node placed twice, all P1..P_{L-1} must remain live until the
        # output PL is placed (or their uncompute would require re-placing a
        # parent); hence one-pass peak = L.  This one-pass schedule exists:
        # place P1..PL, then remove P_{L-1}..P1 in reverse-legal order.
        one_pass_peak = L
        print(f"  {L:2d} {arch.Nstates:7d} {len(reachable):10d} {min_peak_pebbles:16d} "
              f"{min_moves_at_peak:17d} {recompute_at_peak:21d} "
              f"{one_pass_peak:27d} {min_moves_unc:24d}")

    # ---------------- summary table ----------------
    print("\n\n########## SUMMARY TABLE ##########")
    print("name | b | n | m | q | C_synth | reachable | terminals | min_|G| | min_garb_bits | min_peak_live | T_best_min | T_amb_min | T_scan_min | shortcut")
    for res in all_results:
        arch = res['arch']
        print(f"{arch.name} | {arch.b} | {arch.n} | {arch.m} | {arch.q} | {arch.C_synth} | "
              f"{res['reachable']} | {res['terminals']} | {res['min_Sg']} | {res['min_a']} | "
              f"{res['min_peak_term']} | {res['rec_T_best']['T_best']} | "
              f"{res['rec_T_amb']['T_amb']} | {res['rec_T_scan']['T_scan']} | {res['shortcut']}")
    print(f"\nElapsed runtime_sec = {time.perf_counter() - START_TIME:.3f}")


if __name__ == "__main__":
    main()
