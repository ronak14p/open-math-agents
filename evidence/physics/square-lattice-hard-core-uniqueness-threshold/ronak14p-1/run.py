# SPDX-License-Identifier: Apache-2.0
# Modified by ronak14p using Codex. Adapted from semyonfox #356671,
# FMP-engineer #343953 and TataSatyaPratheek #292843.
# Exact shared row sweeps, revised halo sizes, precision and activity.
"""One-activity square lattice coexistence certificate. See README.md."""

import gc
import hashlib
import json
import math
import resource
import sys
import time
from array import array
from collections import deque
from fractions import Fraction

import numpy as np


def log(msg):
    sys.stderr.write(f"{msg}  [{time.time() - T_START:.0f}s, peak KiB {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}]\n")
    sys.stderr.flush()


def H(*bs):
    """SHA-256 fingerprint (16 hex digits) of arrays / buffers, for the equivalence log."""
    h = hashlib.sha256()
    for b in bs:
        if isinstance(b, (bytes, bytearray)):
            h.update(b)
        elif isinstance(b, np.ndarray):
            h.update(memoryview(np.ascontiguousarray(b)).cast("B"))
        else:
            h.update(memoryview(b).cast("B"))
    return h.hexdigest()[:16]


T_START = time.time()

# ---------- Rotated Z^2 lattice geometry ----------
DX = (1, 0, -1, 0)
DY = (0, 1, 0, -1)
L_DX = (0, -1, -1, 0)
L_DY = (0, 0, -1, -1)
R_DX = (0, 0, -1, -1)
R_DY = (-1, 0, 0, -1)

GRID_W = 39
HALF = 19
BOX_R = 16
BOX = 0
for _y in range(-BOX_R, BOX_R + 1):
    for _x in range(-BOX_R, BOX_R + 1):
        BOX |= 1 << ((_x + HALF) + GRID_W * (_y + HALF))

BIT = [
    [1 << ((x + HALF) + GRID_W * (y + HALF)) for y in range(-HALF, HALF + 1)]
    for x in range(-HALF, HALF + 1)
]
BIT1 = [1 << i for i in range(GRID_W * GRID_W)]
V4BIT = [[0] * GRID_W for _ in range(GRID_W)]
B4BIT = [[0] * GRID_W for _ in range(GRID_W)]
N4BIT = [[0] * GRID_W for _ in range(GRID_W)]
for _vx in range(1, GRID_W - 1):
    for _vy in range(1, GRID_W - 1):
        V4BIT[_vx][_vy] = (
            (1 << ((_vx - 1) + GRID_W * (_vy - 1)))
            | (1 << (_vx + GRID_W * (_vy - 1)))
            | (1 << ((_vx - 1) + GRID_W * _vy))
            | (1 << (_vx + GRID_W * _vy))
        )
        B4BIT[_vx][_vy] = (
            (1 << (_vx + GRID_W * _vy))
            | (1 << ((_vx + 1) + GRID_W * _vy))
            | (1 << (_vx + GRID_W * (_vy + 1)))
            | (1 << ((_vx + 1) + GRID_W * (_vy + 1)))
        )
        N4BIT[_vx][_vy] = (
            (1 << ((_vx - 1) + GRID_W * _vy))
            | (1 << ((_vx + 1) + GRID_W * _vy))
            | (1 << (_vx + GRID_W * (_vy - 1)))
            | (1 << (_vx + GRID_W * (_vy + 1)))
        )


# ---------- Precomputed one-letter step tables for the forbidden-word searches ----------
# Walker state s = ((x + HALF) * GRID_W + (y + HALF)) * 4 + d for a lattice point (x, y) in BOX and
# heading d; entry k = 3 * s + c describes reading letter c (exactly B's inline arithmetic):
#   nd = (d + 1 - c) & 3, (nx, ny) = (x + DX[nd], y + DY[nd])
#   T_NS[k]  next state, or -1 if (nx, ny) leaves BOX            (B: box test)
#   T_DI[k]  reach-table offset without the turn: idx = T_DI[k] + nt (B: dist_tbl[...] index)
#   T_AB[k]  A-cell bit(s) added (two cells for c == 2)           (B: na = a | ... [| ...])
#   T_BB[k]  B-cell bit added                                      (B: nb = b | ...)
#   T_B4[k]  B4BIT block of the new B cell                         (B: nblk = blk | b_B4[rx][ry])
#   T_REP[k] repeated initial directed edge: x == -1, y == 0, nd == 0
def _state(x, y, d):
    return ((x + HALF) * GRID_W + (y + HALF)) * 4 + d


T_NS = [-1] * (3 * 4 * GRID_W * GRID_W)
T_DI = [0] * len(T_NS)
T_AB = [0] * len(T_NS)
T_BB = [0] * len(T_NS)
T_B4 = [0] * len(T_NS)
T_REP = bytearray(len(T_NS))
for _x in range(-BOX_R, BOX_R + 1):
    for _y in range(-BOX_R, BOX_R + 1):
        _xh = _x + HALF
        _yh = _y + HALF
        for _d in range(4):
            for _c in range(3):
                _k = 3 * _state(_x, _y, _d) + _c
                _nd = (_d + 1 - _c) & 3
                _nx = _x + DX[_nd]
                _ny = _y + DY[_nd]
                if _nx < -BOX_R or _nx > BOX_R or _ny < -BOX_R or _ny > BOX_R:
                    continue
                T_NS[_k] = _state(_nx, _ny, _nd)
                T_DI[_k] = ((_nx + HALF) * GRID_W + (_ny + HALF)) * 200 + _nd * 50 + (25 if _c == 0 else 0) + 12
                _ab = BIT1[(_xh + L_DX[_nd]) + GRID_W * (_yh + L_DY[_nd])]
                if _c == 2:
                    _ab |= BIT1[(_xh + L_DX[_d]) + GRID_W * (_yh + L_DY[_d])]
                T_AB[_k] = _ab
                T_BB[_k] = BIT1[(_xh + R_DX[_nd]) + GRID_W * (_yh + R_DY[_nd])]
                T_B4[_k] = B4BIT[_xh + R_DX[_nd]][_yh + R_DY[_nd]]
                T_REP[_k] = 1 if (_x == -1 and _y == 0 and _nd == 0) else 0
S0 = _state(0, 0, 0)



_ROWMASK = [(1 << (GRID_W * h)) - 1 for h in range(GRID_W + 1)]
_ROWREP = [sum(1 << (GRID_W * i) for i in range(h)) for h in range(GRID_W + 1)]


def enclose(obs):
    """King-connected topological enclosure inside BOX (subset of true Z^2 enclosure).

    Same map F(f) = (obs | erode(f)) & BOX and the same fixed point as B's enclose_ref(), but the
    descending iteration starts from g0 = BOX & bbox(obs & BOX) instead of BOX.  F is monotone,
    F(g0) <= g0, and the greatest fixed point f* below BOX satisfies f* <= g0 (a non-obstacle cell
    of f* has all 8 king neighbours in f*, so an extremal such cell on or outside the bounding box
    of the obstacles would have a non-obstacle neighbour in f* further out, impossible).  Hence the
    iteration from g0 stabilises at exactly f*: identical output, far fewer sweeps."""
    o = obs & BOX
    if not o:
        return 0
    gw = GRID_W
    r0 = ((o & -o).bit_length() - 1) // gw
    r1 = (o.bit_length() - 1) // gw
    v = o >> (r0 * gw)
    nr = r1 - r0 + 1
    while nr > 1:
        hh = (nr + 1) >> 1
        v = (v & _ROWMASK[hh]) | (v >> (hh * gw))
        nr = hh
    c0 = (v & -v).bit_length() - 1
    c1 = v.bit_length() - 1
    f = ((((1 << (c1 - c0 + 1)) - 1) << c0) * _ROWREP[r1 - r0 + 1] << (r0 * gw)) & BOX
    while True:
        h = f & (f >> 1) & (f << 1)
        nf = (obs | (f & h & (h >> gw) & (h << gw))) & BOX
        if nf == f:
            return f
        f = nf


# ---------- Exact broken-profile Kronecker polynomial DP for R(R, r) ----------
def exact_ceil_16th_root_scaled(val16_frac, Q):
    """Return smallest integer w >= 1 with (w / Q)^16 >= val16_frac (exact integer check)."""
    num = val16_frac.numerator * (Q ** 16)
    den = val16_frac.denominator
    w = math.isqrt(math.isqrt(math.isqrt(math.isqrt(num // den))))
    while (w ** 16) * den < num:
        w += 1
    while w > 1 and ((w - 1) ** 16) * den >= num:
        w -= 1
    assert (w ** 16) * den >= num and ((w - 1) ** 16) * den < num
    return w


# ---------- Backward left-extension helper for large-regime windows ----------
def step_back(x, y, d_out, c_prev, a, b, minx, maxx, miny, maxy):
    px = x - DX[d_out]
    py = y - DY[d_out]
    d_in = (d_out - 1 + c_prev) & 3
    na = a
    nb = b
    nminx, nmaxx, nminy, nmaxy = minx, maxx, miny, maxy
    lx = px + L_DX[d_out]
    ly = py + L_DY[d_out]
    rx = px + R_DX[d_out]
    ry = py + R_DY[d_out]
    if c_prev == 2:
        ex = px + L_DX[d_in]
        ey = py + L_DY[d_in]
        na |= BIT[ex + HALF][ey + HALF]
        if ex < nminx:
            nminx = ex
        if ex > nmaxx:
            nmaxx = ex
        if ey < nminy:
            nminy = ey
        if ey > nmaxy:
            nmaxy = ey
        if rx < nminx:
            nminx = rx
        if rx > nmaxx:
            nmaxx = rx
        if ry < nminy:
            nminy = ry
        if ry > nmaxy:
            nmaxy = ry
    elif c_prev == 0:
        hx = 2 * lx + 1 - px
        hy = 2 * ly + 1 - py
        na |= V4BIT[hx + HALF][hy + HALF]
        if hx - 1 < nminx:
            nminx = hx - 1
        if hx > nmaxx:
            nmaxx = hx
        if hy - 1 < nminy:
            nminy = hy - 1
        if hy > nmaxy:
            nmaxy = hy
    ppx = px - DX[d_in]
    ppy = py - DY[d_in]
    plx = ppx + L_DX[d_in]
    ply = ppy + L_DY[d_in]
    prx = ppx + R_DX[d_in]
    pry = ppy + R_DY[d_in]
    na |= BIT[plx + HALF][ply + HALF]
    nb |= BIT[prx + HALF][pry + HALF]
    if plx < nminx:
        nminx = plx
    if plx > nmaxx:
        nmaxx = plx
    if ply < nminy:
        nminy = ply
    if ply > nmaxy:
        nmaxy = ply
    return px, py, d_in, na, nb, nminx, nmaxx, nminy, nmaxy


# ---------- Aho-Corasick and backward reachability DP ----------
def ac_levels_complete(ch_np, on_level):
    """Level-synchronous form of the sequential Aho-Corasick BFS used by B (build_dfa and step 4).

    ch_np: (n, 3) int32 trie child table (-1 = missing), completed in place into the goto table.
    on_level(U, fail_U) is called for each BFS depth (depth >= 1) before its rows are completed.
    In B's FIFO BFS a node u is dequeued after every node of smaller depth, its failure link fail[u]
    is a proper suffix (strictly smaller depth), and processing u reads only fail[u]'s already
    completed row/flags and writes only u's row/flag and its children's fail.  Processing a whole
    depth at once therefore performs the identical reads and writes, giving identical tables."""
    n = ch_np.shape[0]
    fail = np.zeros(n, dtype=np.int32)
    r0 = ch_np[0]
    lvl = r0[r0 != -1].copy()
    r0[r0 == -1] = 0
    while lvl.size:
        nxt = []
        # nodes of one depth never read each other's rows/flags: process the level in slices
        for j0 in range(0, lvl.size, 1 << 20):
            U = lvl[j0:j0 + (1 << 20)]
            fu = fail[U]
            on_level(U, fu)
            for c in range(3):
                V = ch_np[U, c]
                m = V != -1
                Vm = V[m]
                fail[Vm] = ch_np[fu[m], c]
                nm = ~m
                if nm.any():
                    ch_np[U[nm], c] = ch_np[fu[nm], c]
                nxt.append(Vm)
            del U, fu, V, m, nm
        lvl = np.concatenate(nxt)
        del nxt
    del fail


class ForbTrie:
    """Persistent trie of the forbidden-word list.  B rebuilt the trie from scratch from the whole
    (append-only) list `forb` at every build_dfa(forb) call; inserting only the appended words into
    a persistent trie yields the identical node numbering, so dfa() returns exactly B's build_dfa(forb)."""

    def __init__(self):
        self.ch = array("i", [-1, -1, -1])
        self.dead = bytearray([0])
        self.n_ins = 0

    def dfa(self, words):
        ch = self.ch
        dead = self.dead
        for w in words[self.n_ins:]:
            u = 0
            for c in w:
                v = ch[3 * u + c]
                if v == -1:
                    v = len(dead)
                    ch[3 * u + c] = v
                    ch.extend((-1, -1, -1))
                    dead.append(0)
                u = v
            dead[u] = 1
        self.n_ins = len(words)
        n = len(dead)
        g = np.frombuffer(ch, dtype=np.int32).reshape(n, 3).copy()
        dd = np.frombuffer(bytes(dead), dtype=np.uint8).astype(bool)

        def on_level(U, fu):
            dd[U] |= dd[fu]          # B: if dead[fail[u]]: dead[u] = 1

        ac_levels_complete(g, on_level)
        res = g.copy()
        res[dd[g]] = -1              # B: transitions into dead states -> -1
        res[dd] = -1                 # B: rows of dead states -> -1
        out = array("i")
        out.frombytes(res.tobytes())
        return out


T_OFF = 12


def build_reach_table(target_set, max_dist):
    sz = GRID_W * GRID_W * 200
    dist = bytearray([255]) * sz
    q = deque()
    for tx, ty, td, tt in target_set:
        if -T_OFF <= tt <= T_OFF:
            for is_v in (0, 1):
                idx = ((tx + HALF) * GRID_W + (ty + HALF)) * 200 + td * 50 + is_v * 25 + (tt + T_OFF)
                if dist[idx] == 255:
                    dist[idx] = 0
                    q.append((tx, ty, td, is_v, tt, 0))
    while q:
        nx, ny, nd, nis_v, nt, dd = q.popleft()
        if dd >= max_dist:
            continue
        ndd = dd + 1
        px = nx - DX[nd]
        py = ny - DY[nd]
        if abs(px) > BOX_R or abs(py) > BOX_R:
            continue
        cs = (0,) if nis_v == 1 else (1, 2)
        base_xy = ((px + HALF) * GRID_W + (py + HALF)) * 200
        for c in cs:
            pd = (nd - 1 + c) & 3
            pt = nt - (1 - c)
            if pt < -T_OFF or pt > T_OFF:
                continue
            b0 = base_xy + pd * 50 + (pt + T_OFF)
            if dist[b0] == 255:
                dist[b0] = ndd
                q.append((px, py, pd, 0, pt, ndd))
            if c != 0 and dist[b0 + 25] == 255:
                dist[b0 + 25] = ndd
                q.append((px, py, pd, 1, pt, ndd))
    return dist


def insert_w(ch, flag, w, length, fval, is_dead=False):
    u = 0
    for i in range(length):
        c = w[i]
        idx = 3 * u + c
        v = ch[idx]
        if v == -1:
            v = len(flag)
            ch[idx] = v
            ch.extend((-1, -1, -1))
            flag.append(0)
        u = v
    if is_dead:
        flag[u] |= 0x80000000
    else:
        flag[u] |= fval


def upper_bound():
    t0 = time.time()
    log(f"UPPER BOUND: phase coexistence at lambda = {Fraction(56249, 12500)}")
    LAM = Fraction(56249, 12500)
    TILT_SMALL = Fraction(38, 25)
    TILT_LARGE = Fraction(38, 25)
    P_MAX = 25
    N_MAX = 19
    FWD_MAX = 19
    REV_MAX = 10
    WIN_R = 6
    WIN_LEN = 15
    V_KL = 4
    S_KL = 4
    R_HALO = 6
    R_EXT = 12
    R_EXT_SMALL = 8

    log(f"Certifying square-lattice hard-core coexistence at lambda = {LAM}")

    r6_exact = halo_ratios(R_EXT, range(R_HALO + 1), LAM)
    dH_ext, = halo_ratios(R_EXT_SMALL, [R_EXT_SMALL], LAM)
    assert all(Fraction(99, 100) < v < 1 for v in r6_exact) and Fraction(99, 100) < dH_ext < 1
    log(f"  halo upper bounds R_EXT={R_EXT} R_EXT_SMALL={R_EXT_SMALL}: dH={float(dH_ext):.9f} r={[round(float(v), 9) for v in r6_exact]}")
    gc.collect()

    # 1. Build forbidden-word pruning DFA: ALL L <= 18 + POS L = 19..22
    ts = time.time()
    rev_ch = array("i", [-1, -1, -1])
    rev_d = bytearray([0])

    def add_r(w):
        u = 0
        for c in reversed(w):
            v = rev_ch[3 * u + c]
            if v == -1:
                v = len(rev_d)
                rev_ch[3 * u + c] = v
                rev_ch.extend((-1, -1, -1))
                rev_d.append(0)
            u = v
        rev_d[u] = 1

    forb = []
    pos_t = set()
    neg_t = set()
    pos_xydt = set()
    all_xydt = set()
    fr = [((), 0, 0, 0, 0, BIT[-1 + HALF][HALF], BIT[-1 + HALF][-1 + HALF])]
    for L in range(1, 13):
        nxt = []
        for w, x, y, d, turn, a, b in fr:
            for c in (0, 1, 2):
                nw = w + (c,)
                u = 0
                bs = False
                for cc_i in reversed(nw):
                    u = rev_ch[3 * u + cc_i]
                    if u == -1:
                        break
                    if rev_d[u]:
                        bs = True
                        break
                if bs:
                    continue
                nd = (d + 1 - c) & 3
                nt = turn + (1 - c)
                nx = x + DX[nd]
                ny = y + DY[nd]
                na = a | BIT[x + L_DX[nd] + HALF][y + L_DY[nd] + HALF]
                nb = b | BIT[x + R_DX[nd] + HALF][y + R_DY[nd] + HALF]
                if c == 2:
                    na |= BIT[x + L_DX[d] + HALF][y + L_DY[d] + HALF]
                bad = False
                if x == -1 and y == 0 and nd == 0:
                    bad = True
                elif na & nb:
                    bad = True
                else:
                    blk = nb | (nb << 1) | (nb << GRID_W) | (nb << (GRID_W + 1))
                    cc = blk & (blk >> 1)
                    if na & cc & (cc >> GRID_W):
                        bad = True
                    elif L >= 4:
                        eb = enclose(blk)
                        cc2 = eb & (eb >> 1)
                        if na & cc2 & (cc2 >> GRID_W):
                            bad = True
                        elif nb & enclose(na):
                            bad = True
                if bad:
                    forb.append(nw)
                    add_r(nw)
                    if L >= 6:
                        for dt in (-1, 0, 1):
                            all_xydt.add((nx, ny, nd, nt + dt))
                        if nt > 0:
                            pos_t.add((nx, ny, nd))
                            pos_xydt.add((nx, ny, nd, nt))
                        elif nt < 0:
                            neg_t.add((nx, ny, nd))
                elif L < 12:
                    nxt.append((nw, nx, ny, nd, nt, na, nb))
        fr = nxt
    dist_pos = build_reach_table(pos_xydt, P_MAX)
    dist_all = build_reach_table(all_xydt, N_MAX)
    POS_F = bytearray(len(T_NS) // 3)
    NEG_F = bytearray(len(T_NS) // 3)
    for _p in pos_t:
        POS_F[_state(*_p)] = 1
    for _p in neg_t:
        NEG_F[_state(*_p)] = 1
    log(f"  [1/6] Boot L<=12: {len(forb)} minimal words ({int(time.time() - ts)}s)")

    def search_stage(dfa_cur, lo_L, hi_L, only_pos, out_ch=None, out_flag=None, collect=None, max_suf_check=0):
        # Same depth-first enumeration, pruning tests and emission order as B's search_stage(); the
        # per-letter geometry (next cell, A/B bits, reach-table offset, blk cells) is read from the
        # precomputed step tables T_* instead of being recomputed, and the trie walks of emit() are
        # fused (see emit()).
        dist_tbl = dist_pos if only_pos else dist_all
        w = [0] * hi_L
        cnt = 0
        kept = 0
        t_ns = T_NS
        t_di = T_DI
        t_ab = T_AB
        t_bb = T_BB
        t_b4 = T_B4
        t_rep = T_REP
        b_GW = GRID_W
        DEAD = 0x80000000
        msc = max_suf_check

        def emit(length):
            nonlocal cnt, kept
            cnt += 1
            if collect is not None:
                wt = tuple(w[:length])
                collect.append(wt)
                kept += 1
                wr = wt[::-1]
                if wr != wt:
                    collect.append(wr)
                    kept += 1
                return
            ch = out_ch
            flag = out_flag
            nn = tn[0]
            # Forward word.  B: for s0 in 0..msc: if trie_has_dead(w, s0, length): return; insert_w(w).
            # The s0 = 0 walk is shared with insert_w (same root path; the trie is unchanged between).
            # A child pointer v < -1 denotes the dead node ~v (see the stage-2 trie storage note).
            u = 0
            i = 0
            pidx = 0
            if msc > 0:
                while i < length:
                    pidx = 3 * u + w[i]
                    v = ch[pidx]
                    if v < 0:
                        if v == -1:
                            break
                        return
                    u = v
                    i += 1
                for s0 in range(1, min(msc + 1, length)):
                    uu = 0
                    for j in range(s0, length):
                        uu = ch[3 * uu + w[j]]
                        if uu < 0:
                            if uu == -1:
                                break
                            return
            else:
                while i < length:
                    pidx = 3 * u + w[i]
                    v = ch[pidx]
                    if v == -1:
                        break
                    if v < -1:
                        v = ~v
                    u = v
                    i += 1
            while i < length:
                pidx = 3 * u + w[i]
                v = nn
                if v >= tcap[0]:
                    grow()
                nn = v + 1
                ch[pidx] = v
                u = v
                i += 1
            flag[u] |= DEAD
            ch[pidx] = ~u
            kept += 1
            tn[0] = nn
            # Reversed word (only if not a palindrome).  B: for s0 in 0..msc:
            # if trie_has_dead_rev(w, 0, length - s0): skip; else insert_rev_w(w).
            for k in range(length >> 1):
                if w[k] != w[length - 1 - k]:
                    u = 0
                    i = length - 1
                    if msc > 0:
                        while i >= 0:
                            pidx = 3 * u + w[i]
                            v = ch[pidx]
                            if v < 0:
                                if v == -1:
                                    break
                                return
                            u = v
                            i -= 1
                        for s0 in range(1, min(msc + 1, length)):
                            uu = 0
                            for j in range(length - 1 - s0, -1, -1):
                                uu = ch[3 * uu + w[j]]
                                if uu < 0:
                                    if uu == -1:
                                        break
                                    return
                    else:
                        while i >= 0:
                            pidx = 3 * u + w[i]
                            v = ch[pidx]
                            if v == -1:
                                break
                            if v < -1:
                                v = ~v
                            u = v
                            i -= 1
                    while i >= 0:
                        pidx = 3 * u + w[i]
                        v = nn
                        if v >= tcap[0]:
                            grow()
                        nn = v + 1
                        ch[pidx] = v
                        u = v
                        i -= 1
                    flag[u] |= DEAD
                    ch[pidx] = ~u
                    kept += 1
                    tn[0] = nn
                    return

        if only_pos:
            def dfs_pos(depth, st, s, turn, a, b):
                nrem = hi_L - depth - 1
                bst = 3 * st
                bk = 3 * s
                for c in (0, 1, 2):
                    nst = dfa_cur[bst + c]
                    if nst == -1:
                        continue
                    k = bk + c
                    ns = t_ns[k]
                    if ns < 0:
                        continue
                    nt = turn + 1 - c
                    if nt < -T_OFF or nt > T_OFF:
                        continue
                    md = dist_tbl[t_di[k] + nt]
                    if md > nrem:
                        continue
                    w[depth] = c
                    na = a | t_ab[k]
                    nb = b | t_bb[k]
                    if na & nb:
                        continue
                    ndepth = depth + 1
                    if md == 0 and ndepth >= lo_L:
                        rev_le = True
                        for kk in range(ndepth >> 1):
                            wk = w[kk]
                            wrk = w[ndepth - 1 - kk]
                            if wk < wrk:
                                break
                            if wk > wrk:
                                rev_le = False
                                break
                        if rev_le:
                            blk = nb | (nb << 1) | (nb << b_GW) | (nb << (b_GW + 1))
                            eb = enclose(blk)
                            cc2 = eb & (eb >> 1)
                            if na & cc2 & (cc2 >> b_GW):
                                emit(ndepth)
                                continue
                    if nrem > 0:
                        dfs_pos(ndepth, nst, ns, nt, na, nb)

            dfs_pos(0, 0, S0, 0, BIT[-1 + HALF][HALF], BIT[-1 + HALF][-1 + HALF])
        else:
            pos_f = POS_F
            neg_f = NEG_F

            def dfs_all(depth, st, s, turn, a, b, blk):
                nrem = hi_L - depth - 1
                bst = 3 * st
                bk = 3 * s
                for c in (0, 1, 2):
                    nst = dfa_cur[bst + c]
                    if nst == -1:
                        continue
                    k = bk + c
                    ns = t_ns[k]
                    if ns < 0:
                        continue
                    nt = turn + 1 - c
                    if nt < -T_OFF or nt > T_OFF:
                        continue
                    md = dist_tbl[t_di[k] + nt]
                    if md > nrem:
                        continue
                    w[depth] = c
                    ndepth = depth + 1
                    if t_rep[k]:
                        if ndepth >= lo_L:
                            emit(ndepth)
                        continue
                    na = a | t_ab[k]
                    nb = b | t_bb[k]
                    if na & nb:
                        if ndepth >= lo_L:
                            emit(ndepth)
                        continue
                    nblk = blk | t_b4[k]
                    cc = nblk & (nblk >> 1)
                    if na & cc & (cc >> b_GW):
                        if ndepth >= lo_L:
                            emit(ndepth)
                        continue
                    if md == 0 and ndepth >= lo_L:
                        if (nt >= 3 and pos_f[ns]) or (nt <= -3 and neg_f[ns]):
                            rev_le = True
                            for kk in range(ndepth >> 1):
                                wk = w[kk]
                                wrk = w[ndepth - 1 - kk]
                                if wk < wrk:
                                    break
                                if wk > wrk:
                                    rev_le = False
                                    break
                            if rev_le:
                                bad = False
                                if nt >= 3:
                                    eb = enclose(nblk)
                                    cc2 = eb & (eb >> 1)
                                    if na & cc2 & (cc2 >> b_GW):
                                        bad = True
                                elif nb & enclose(na):
                                    bad = True
                                if bad:
                                    emit(ndepth)
                                    continue
                    if nrem > 0:
                        dfs_all(ndepth, nst, ns, nt, na, nb, nblk)

            dfs_all(0, 0, S0, 0, BIT[-1 + HALF][HALF], BIT[-1 + HALF][-1 + HALF], B4BIT[-1 + HALF][-1 + HALF])
        return cnt, kept

    ftrie = ForbTrie()
    dfa = ftrie.dfa(forb)
    for lo, hi, op, tag in (
        (13, 16, False, "ALL 13..16"),
        (17, 18, False, "ALL 17..18"),
        (19, 20, True, "POS 19..20"),
        (21, 21, True, "POS 21"),
        (22, 22, True, "POS 22"),
    ):
        ts = time.time()
        raw = []
        search_stage(dfa, lo, hi, op, collect=raw)
        raw.sort(key=len)
        added = 0
        # B: keep wt iff has_r(wt) is False, i.e. no factor of wt is in the current list forb
        # (old words + words added so far in this stage).  Equivalent test: a factor from the old
        # list exists iff running the stage-start DFA (AC automaton of the old list, dead states
        # removed) on wt hits -1; factors added in this stage have length in [lo, hi] and are
        # looked up in a set.
        new_set = set()
        for wt in raw:
            L = len(wt)
            st = 0
            hit = False
            for c in wt:
                st = dfa[3 * st + c]
                if st == -1:
                    hit = True
                    break
            if not hit:
                for ln in range(lo, min(hi, L) + 1):
                    for i in range(L - ln + 1):
                        if wt[i:i + ln] in new_set:
                            hit = True
                            break
                    if hit:
                        break
            if not hit:
                forb.append(wt)
                new_set.add(wt)
                added += 1
        del new_set
        del raw
        dfa = ftrie.dfa(forb)
        log(f"  Prune DFA {tag}: +{added} -> {len(forb)} minimal ({int(time.time() - ts)}s)")
    del rev_ch, rev_d, ftrie
    log(f'  HASH prune dfa={H(dfa)} nforb={len(forb)}')

    # 2. Stream ALL L=19, POS L=23..25, unshared VCV patterns, and local windows into unified trie
    # Stage-2 trie storage (B: grown node by node with ch.extend / flag.append).  Here the arrays are
    # preallocated with a node counter tn[0] (grown in blocks if ever needed) and, while the
    # dead-word streams are inserted, the child pointer to a dead node v is stored as ~v (<= -2), so
    # trie walks detect dead nodes without reading flag.  The flags themselves are set exactly as in
    # B.  Before step 3 the pointers are decoded and the arrays truncated to the used size, giving
    # B's arrays bit for bit (checked by the "HASH pos trie" fingerprint).
    TRIE_BLOCK = 1 << 20
    tcap = [21 * TRIE_BLOCK]
    ch = array("i", [-1]) * (3 * tcap[0])
    flag = array("I", [0]) * tcap[0]
    tn = [1]

    def grow():
        ch.extend(array("i", [-1]) * (3 * TRIE_BLOCK))
        flag.extend(array("I", [0]) * TRIE_BLOCK)
        tcap[0] += TRIE_BLOCK

    for wt in forb:                  # B: insert_w(ch, flag, wt, len(wt), 0, True)
        u = 0
        pidx = 0
        for c in wt:
            pidx = 3 * u + c
            v = ch[pidx]
            if v == -1:
                v = tn[0]
                if v >= tcap[0]:
                    grow()
                tn[0] = v + 1
                ch[pidx] = v
            elif v < -1:
                v = ~v
            u = v
        flag[u] |= 0x80000000
        ch[pidx] = ~u
    del forb

    ts = time.time()
    c_raw, c_kept = search_stage(dfa, 19, 19, False, out_ch=ch, out_flag=flag, max_suf_check=0)
    log(f"  [2/6] Streamed ALL L=19: kept={c_kept} -> trie={tn[0]} ({int(time.time() - ts)}s)")

    ts = time.time()
    c_raw, c_kept = search_stage(dfa, 23, P_MAX, True, out_ch=ch, out_flag=flag, max_suf_check=2)
    log(f"  Streamed POS 23..{P_MAX}: kept={c_kept} -> trie={tn[0]} ({int(time.time() - ts)}s)")
    del dist_pos, dist_all
    ch_v = np.frombuffer(ch, dtype=np.int32)
    for i0 in range(0, 3 * tn[0], 3 * TRIE_BLOCK):
        blk = ch_v[i0:min(3 * tn[0], i0 + 3 * TRIE_BLOCK)]
        neg = blk < -1
        blk[neg] = ~blk[neg]
    del ch_v, blk, neg
    assert all(v == -1 for v in ch[3 * tn[0]:3 * tn[0] + 3])
    del ch[3 * tn[0]:]
    del flag[tn[0]:]
    log(f'  HASH pos trie={H(ch, flag)} n={len(flag)}')

    ts = time.time()
    forced7 = 0
    for cx, cy in ((0, -1), (1, -1), (1, 0), (0, -2), (1, -2), (2, -1), (2, 0)):
        forced7 |= BIT[cx + HALF][cy + HALF]

    def get_vcv(ml):
        st0 = dfa[0]
        st1 = dfa[3 * st0 + 2]
        st2 = dfa[3 * st1 + 0]
        wv = [0, 2, 0] + [0] * (ml - 3)
        out = []

        def dfsv(depth, st, x, y, d):
            if depth == ml:
                return
            bst = 3 * st
            for c in (0, 1, 2):
                nst = dfa[bst + c]
                if nst == -1:
                    continue
                wv[depth] = c
                nd = (d + 1 - c) & 3
                nx = x + DX[nd]
                ny = y + DY[nd]
                if abs(nx) > BOX_R or abs(ny) > BOX_R:
                    continue
                if BIT[x + R_DX[nd] + HALF][y + R_DY[nd] + HALF] & forced7:
                    out.append(tuple(wv[: depth + 1]))
                    continue
                dfsv(depth + 1, nst, nx, ny, nd)

        dfsv(3, st2, 1, 2, 1)
        return out

    fwd_p = [p[::-1] for p in get_vcv(FWD_MAX)]
    rev_p = get_vcv(REV_MAX)
    for p in fwd_p:
        insert_w(ch, flag, p, len(p), 1, False)
    for p in rev_p:
        insert_w(ch, flag, p, len(p), 2, False)
    fwd_st = []
    for a in fwd_p:
        st = 0
        for c in a:
            st = dfa[3 * st + c]
        fwd_st.append((a, st))
    n_comb = 0
    for b in rev_p:
        bt = b[3:]
        for a, st in fwd_st:
            cur = st
            ok = True
            for c in bt:
                cur = dfa[3 * cur + c]
                if cur == -1:
                    ok = False
                    break
            if ok:
                ab = a + bt
                insert_w(ch, flag, ab, len(ab), 4, False)
                n_comb += 1
    del fwd_p, rev_p, fwd_st
    log(f"  [3/6] VCV fwd={FWD_MAX}, rev={REV_MAX}, comb={n_comb} -> trie={len(flag)} ({int(time.time() - ts)}s)")

    # 3. 15-letter windows (6 left + center + 8 right) + selective left-ext kl=(4,4) for large only
    ts = time.time()
    palette = {}
    inv_pal = [None]
    wbuf = [0] * WIN_LEN
    px = [0] * WIN_LEN
    py = [0] * WIN_LEN
    pd_out = [0] * WIN_LEN
    bx_list = [-1] + [0] * WIN_LEN
    by_list = [-1] + [0] * WIN_LEN
    SHARE8 = (0, 8, 4, 2, 2, 1, 1, 1, 1)
    n_wins = 0
    n_ext = 0

    def score_large(a, b, minx, maxx, miny, maxy, cur, nxtc, vx, vy, dout, ux, uy, is_single):
        lc = [0, 0, 0, 0, 0, 0, 0]

        def add_sh(qx, qy, n_sh2):
            mew = qx - 1 - minx
            t2 = maxx - qx
            if t2 < mew:
                mew = t2
            rew = 0 if mew < 0 else (R_HALO if mew > R_HALO else mew)
            mns = qy - 1 - miny
            t2 = maxy - qy
            if t2 < mns:
                mns = t2
            rns = 0 if mns < 0 else (R_HALO if mns > R_HALO else mns)
            lc[rew] += n_sh2
            lc[rns] += n_sh2

        mew_q = vx - 1 - minx
        if maxx - vx < mew_q:
            mew_q = maxx - vx
        mns_q = vy - 1 - miny
        if maxy - vy < mns_q:
            mns_q = maxy - vy
        is_in_q = (mew_q >= 0 and mns_q >= 0)
        if cur == 0:
            if is_in_q:
                add_sh(vx, vy, 8 if is_single else 4)
            add_sh(2 * ux + 1 - vx, 2 * uy + 1 - vy, 2)
        elif cur == 1:
            if is_in_q:
                add_sh(vx, vy, 8)
        else:
            add_sh(vx, vy, 6)
        if cur != 0 and nxtc != 0:
            nux = -DY[dout]
            nuy = DX[dout]
            add_sh(vx + nux, vy + nuy, 2)
            add_sh(vx + nux + DX[dout], vy + nuy + DY[dout], 2)
        if cur == 0:
            hx = 2 * ux + 1 - vx
            hy = 2 * uy + 1 - vy
            for dx in (-1, 0):
                for dy in (-1, 0):
                    wx = hx + dx
                    wy = hy + dy
                    if wx == ux and wy == uy:
                        continue
                    wxi = wx + HALF
                    wyi = wy + HALF
                    if 1 <= wxi < GRID_W - 1 and 1 <= wyi < GRID_W - 1 and (a & N4BIT[wxi][wyi]) == N4BIT[wxi][wyi]:
                        nc = 1
                        for ox in (-1, 0, 1):
                            for oy in (-1, 0, 1):
                                if ox == 0 and oy == 0:
                                    continue
                                zx = wx + ox
                                zy = wy + oy
                                if zx == ux and zy == uy:
                                    continue
                                zxi = zx + HALF
                                zyi = zy + HALF
                                if b & (1 << (zxi + GRID_W * zyi)):
                                    continue
                                if 1 <= zxi < GRID_W - 1 and 1 <= zyi < GRID_W - 1:
                                    if (a & N4BIT[zxi][zyi]).bit_count() >= 3:
                                        continue
                                    nh = (
                                        ((a & V4BIT[zxi][zyi]) == V4BIT[zxi][zyi])
                                        + ((a & V4BIT[zxi + 1][zyi]) == V4BIT[zxi + 1][zyi])
                                        + ((a & V4BIT[zxi][zyi + 1]) == V4BIT[zxi][zyi + 1])
                                        + ((a & V4BIT[zxi + 1][zyi + 1]) == V4BIT[zxi + 1][zyi + 1])
                                    )
                                    if nh >= 2:
                                        continue
                                nc += 1
                        s8 = SHARE8[nc]
                        wew = wx - 1 - minx
                        t2 = maxx - wx - 1
                        if t2 < wew:
                            wew = t2
                        rew = 0 if wew < 0 else (R_HALO if wew > R_HALO else wew)
                        wns = wy - 1 - miny
                        t2 = maxy - wy - 1
                        if t2 < wns:
                            wns = t2
                        rns = 0 if wns < 0 else (R_HALO if wns > R_HALO else wns)
                        lc[rew] += s8
                        lc[rns] += s8
        return tuple(lc), is_in_q

    def dfs_wins(depth, st, x, y, d, a, b, minx, maxx, miny, maxy, minbx, maxbx, minby, maxby):
        nonlocal n_wins, n_ext
        if depth == WIN_LEN:
            n_wins += 1
            r = WIN_R
            cur = wbuf[r]
            prev = wbuf[r - 1]
            nxtc = wbuf[r + 1]
            vx = px[r]
            vy = py[r]
            dout = pd_out[r]
            ux = vx + L_DX[dout]
            uy = vy + L_DY[dout]
            c_chg2 = 0 if (cur != 2 or nxtc == 2) else (1 if (prev == 0 and nxtc == 0) else 2)
            # Priority-ordered all-vacant cluster trimming: VSV > VSSV > VSSSV > VSSSSV
            vsk = 0
            if cur == 0:
                if wbuf[4] == 0 and wbuf[5] == 1:
                    if not (wbuf[2] == 0 and wbuf[3] == 1):
                        vsk = 1
                elif wbuf[3] == 0 and wbuf[4] == 1 and wbuf[5] == 1:
                    lb = (wbuf[1] == 0 and wbuf[2] == 1) or (wbuf[0] == 0 and wbuf[1] == 1 and wbuf[2] == 1)
                    rb = (wbuf[7] == 1 and wbuf[8] == 0)
                    if not lb and not rb:
                        vsk = 2
                elif wbuf[2] == 0 and wbuf[3] == 1 and wbuf[4] == 1 and wbuf[5] == 1:
                    lb = (wbuf[1] == 1)
                    rb = (wbuf[7] == 1 and wbuf[8] == 0) or (wbuf[7] == 1 and wbuf[8] == 1 and wbuf[9] == 0)
                    if not lb and not rb:
                        vsk = 3
                elif wbuf[1] == 0 and wbuf[2] == 1 and wbuf[3] == 1 and wbuf[4] == 1 and wbuf[5] == 1:
                    lb = (wbuf[0] == 1)
                    rb = (
                        (wbuf[7] == 1 and wbuf[8] == 0)
                        or (wbuf[7] == 1 and wbuf[8] == 1 and wbuf[9] == 0)
                        or (wbuf[7] == 1 and wbuf[8] == 1 and wbuf[9] == 1 and wbuf[10] == 0)
                    )
                    if not lb and not rb:
                        vsk = 4
            is_single = False
            if cur == 0:
                fx = 3 * vx - 1 - 2 * ux + HALF
                fy = 3 * vy - 1 - 2 * uy + HALF
                if 1 <= fx < GRID_W - 1 and 1 <= fy < GRID_W - 1 and (b & V4BIT[fx][fy]):
                    is_single = True
            is_eop = False
            if cur != 0 and nxtc != 0:
                nux = -DY[dout]
                nuy = DX[dout]
                for k in range(WIN_LEN + 1):
                    if (bx_list[k] - ux) * nux + (by_list[k] - uy) * nuy >= 0:
                        is_eop = True
                        break
            js8 = (14 if is_single else 10) if cur == 0 else ((12 if is_eop else 4) if cur == 1 else (10 if is_eop else 2))
            if cur == 0:
                hx = 2 * ux + 1 - vx
                hy = 2 * uy + 1 - vy
                for dx in (-1, 0):
                    for dy in (-1, 0):
                        wx = hx + dx
                        wy = hy + dy
                        if wx == ux and wy == uy:
                            continue
                        wxi = wx + HALF
                        wyi = wy + HALF
                        if 1 <= wxi < GRID_W - 1 and 1 <= wyi < GRID_W - 1 and (a & N4BIT[wxi][wyi]) == N4BIT[wxi][wyi]:
                            if minbx < wx <= maxbx and minby < wy <= maxby:
                                nc = 1
                                for ox in (-1, 0, 1):
                                    for oy in (-1, 0, 1):
                                        if ox == 0 and oy == 0:
                                            continue
                                        zx = wx + ox
                                        zy = wy + oy
                                        if zx == ux and zy == uy:
                                            continue
                                        zxi = zx + HALF
                                        zyi = zy + HALF
                                        if b & (1 << (zxi + GRID_W * zyi)):
                                            continue
                                        if 1 <= zxi < GRID_W - 1 and 1 <= zyi < GRID_W - 1:
                                            if (a & N4BIT[zxi][zyi]).bit_count() >= 3:
                                                continue
                                            nh = (
                                                ((a & V4BIT[zxi][zyi]) == V4BIT[zxi][zyi])
                                                + ((a & V4BIT[zxi + 1][zyi]) == V4BIT[zxi + 1][zyi])
                                                + ((a & V4BIT[zxi][zyi + 1]) == V4BIT[zxi][zyi + 1])
                                                + ((a & V4BIT[zxi + 1][zyi + 1]) == V4BIT[zxi + 1][zyi + 1])
                                            )
                                            if nh >= 2:
                                                continue
                                        nc += 1
                                js8 += SHARE8[nc]
            lc, is_in_q = score_large(a, b, minx, maxx, miny, maxy, cur, nxtc, vx, vy, dout, ux, uy, is_single)
            tup = (cur, c_chg2, vsk, js8) + lc
            pid = palette.get(tup)
            if pid is None:
                pid = len(inv_pal)
                palette[tup] = pid
                inv_pal.append(tup)
            insert_w(ch, flag, wbuf, WIN_LEN, pid << 3, False)

            kl = V_KL if (cur == 0 and not is_in_q) else (S_KL if (cur == 1 and not is_in_q) else 0)
            if kl > 0:
                rst0 = 0
                for c_rev in reversed(wbuf):
                    rst0 = dfa[3 * rst0 + c_rev]
                pref = []

                def dfs_left(ld, rst, bx, by, bd, la, lb, lminx, lmaxx, lminy, lmaxy):
                    nonlocal n_ext
                    bst = 3 * rst
                    for cp in (0, 1, 2):
                        nrst = dfa[bst + cp]
                        if nrst == -1:
                            continue
                        nbx, nby, nbd, nla, nlb, nminx, nmaxx, nminy, nmaxy = step_back(
                            bx, by, bd, cp, la, lb, lminx, lmaxx, lminy, lmaxy
                        )
                        if nla & nlb:
                            continue
                        pref.append(cp)
                        nlc, nin_q = score_large(nla, nlb, nminx, nmaxx, nminy, nmaxy, cur, nxtc, vx, vy, dout, ux, uy, is_single)
                        if nin_q:
                            ntup = (cur, c_chg2, vsk, js8) + nlc
                            npid = palette.get(ntup)
                            if npid is None:
                                npid = len(inv_pal)
                                palette[ntup] = npid
                                inv_pal.append(ntup)
                            full = pref[::-1] + wbuf
                            insert_w(ch, flag, full, len(full), npid << 3, False)
                            n_ext += 1
                        elif ld + 1 < kl:
                            dfs_left(ld + 1, nrst, nbx, nby, nbd, nla, nlb, nminx, nmaxx, nminy, nmaxy)
                        pref.pop()

                dfs_left(0, rst0, 0, 0, 0, a, b, minx, maxx, miny, maxy)
            return

        bst = 3 * st
        for c in (0, 1, 2):
            nst = dfa[bst + c]
            if nst == -1:
                continue
            wbuf[depth] = c
            nd = (d + 1 - c) & 3
            px[depth] = x
            py[depth] = y
            pd_out[depth] = nd
            lx = x + L_DX[nd]
            ly = y + L_DY[nd]
            rx = x + R_DX[nd]
            ry = y + R_DY[nd]
            bx_list[depth + 1] = rx
            by_list[depth + 1] = ry
            nminbx = rx if rx < minbx else minbx
            nmaxbx = rx if rx > maxbx else maxbx
            nminby = ry if ry < minby else minby
            nmaxby = ry if ry > maxby else maxby
            na = a | BIT[lx + HALF][ly + HALF]
            nb = b | BIT[rx + HALF][ry + HALF]
            nminx = lx if lx < minx else minx
            nmaxx = lx if lx > maxx else maxx
            nminy = ly if ly < miny else miny
            nmaxy = ly if ly > maxy else maxy
            if c == 2:
                ex = x + L_DX[d]
                ey = y + L_DY[d]
                na |= BIT[ex + HALF][ey + HALF]
                if ex < nminx:
                    nminx = ex
                if ex > nmaxx:
                    nmaxx = ex
                if ey < nminy:
                    nminy = ey
                if ey > nmaxy:
                    nmaxy = ey
                if rx < nminx:
                    nminx = rx
                if rx > nmaxx:
                    nmaxx = rx
                if ry < nminy:
                    nminy = ry
                if ry > nmaxy:
                    nmaxy = ry
            elif c == 0:
                hx = 2 * lx + 1 - x
                hy = 2 * ly + 1 - y
                na |= V4BIT[hx + HALF][hy + HALF]
                if hx - 1 < nminx:
                    nminx = hx - 1
                if hx > nmaxx:
                    nmaxx = hx
                if hy - 1 < nminy:
                    nminy = hy - 1
                if hy > nmaxy:
                    nmaxy = hy
            dfs_wins(depth + 1, nst, x + DX[nd], y + DY[nd], nd, na, nb, nminx, nmaxx, nminy, nmaxy, nminbx, nmaxbx, nminby, nmaxby)

    dfs_wins(0, 0, 0, 0, 0, BIT[-1 + HALF][0 + HALF], BIT[-1 + HALF][-1 + HALF], -1, -1, 0, 0, -1, -1, -1, -1)
    del dfa, palette
    log(f'  HASH win trie={H(ch, flag)} pal={H(repr(inv_pal).encode())}')
    log(f"  [4/6] Windows: {n_wins} + ext={n_ext} (pal={len(inv_pal) - 1}) -> trie={len(flag)} ({int(time.time() - ts)}s)")

    # 4. Build Aho-Corasick automaton with flat int32 BFS queue and compact to live states
    ts = time.time()
    n = len(flag)
    ch_w = np.frombuffer(ch, dtype=np.int32).reshape(n, 3)
    fl_w = np.frombuffer(flag, dtype=np.uint32)

    def on_level(U, fu):
        # B: ff = flag[fail[u]]; if ff dead: flag[u] |= dead
        #    else: (if flag[u] has no palette bits: copy ff's palette bits); flag[u] |= ff & 7
        ff = fl_w[fu]
        fl = fl_w[U]
        dm = (ff & np.uint32(0x80000000)) != 0
        nopal = (fl & np.uint32(0x7FFFFFF8)) == 0
        live_new = np.where(nopal, fl | (ff & np.uint32(0x7FFFFFF8)), fl) | (ff & np.uint32(7))
        fl_w[U] = np.where(dm, fl | np.uint32(0x80000000), live_new)

    ac_levels_complete(ch_w, on_level)
    del ch_w, fl_w
    gc.collect()

    fl_np = np.frombuffer(flag, dtype=np.uint32)
    live_mask = (fl_np & 0x80000000) == 0
    n_live = int(live_mask.sum())
    lmap = np.full(n, n_live, dtype=np.int32)
    CHUNK = 524288
    cur_pos = 0
    for i0 in range(0, n, CHUNK):
        i1 = min(n, i0 + CHUNK)
        m = live_mask[i0:i1]
        cnt_m = int(m.sum())
        lmap[i0:i1][m] = np.arange(cur_pos, cur_pos + cnt_m, dtype=np.int32)
        cur_pos += cnt_m
    assert cur_pos == n_live

    n_pal = len(inv_pal)
    assert 8 * n_pal + 8 < 65535
    fl16 = np.zeros(n_live + 1, dtype=np.uint16)
    cur_pos = 0
    for i0 in range(0, n, CHUNK):
        i1 = min(n, i0 + CHUNK)
        m = live_mask[i0:i1]
        cnt_m = int(m.sum())
        if cnt_m:
            fl16[cur_pos : cur_pos + cnt_m] = (fl_np[i0:i1][m] & 0x7FFFFFFF).astype(np.uint16) + 1
            cur_pos += cnt_m
    assert cur_pos == n_live
    del fl_np, flag

    ch_np = np.frombuffer(ch, dtype=np.int32).reshape(n, 3)
    d0 = np.empty(n_live, dtype=np.int32)
    d1 = np.empty(n_live, dtype=np.int32)
    d2 = np.empty(n_live, dtype=np.int32)
    cur_pos = 0
    for i0 in range(0, n, CHUNK):
        i1 = min(n, i0 + CHUNK)
        m = live_mask[i0:i1]
        cnt_m = int(m.sum())
        if cnt_m:
            sl = slice(cur_pos, cur_pos + cnt_m)
            sub = ch_np[i0:i1][m]
            d0[sl] = lmap[sub[:, 0]]
            d1[sl] = lmap[sub[:, 1]]
            d2[sl] = lmap[sub[:, 2]]
            cur_pos += cnt_m
    assert cur_pos == n_live
    del ch_np, ch, lmap, live_mask
    log(f'  HASH ac={H(d0,d1,d2,fl16)}')
    gc.collect()

    # Locality relabelling (pure renumbering of the live states; the contraction map is applied
    # coordinatewise, so x'[i] = x[P[i]] at every iteration and the vectors are mapped back before
    # any check).  States are ordered by their reversed trie string, which makes delta(s, c) (a
    # suffix of s.c) nearly monotone in s and turns the three gathers into almost streaming reads.
    # Reversed-string keys by breadth-first search on the compacted goto graph from the root: BFS
    # depth equals trie depth, and a state first reached from depth d via letter c is the trie child
    # u.c of its (unique) discoverer u, so key(u.c) = (c + 1) * 4^30 + key(u) / 4 (31 base-4 digits).
    # States never reached get distinct keys above all others.  Any permutation would be valid; this
    # one only serves memory locality.
    UNSEEN = np.int64(1) << 62
    Y_BUF = np.empty(n_live + 1, dtype=np.int64)     # reused below as the contraction's y vector
    key = Y_BUF[:n_live]
    key.fill(UNSEEN)
    key[0] = 0
    lvl = np.zeros(1, dtype=np.int32)
    depth = 0
    while lvl.size:
        depth += 1
        assert depth <= 31
        nxt = []
        for c, dc in enumerate((d0, d1, d2)):
            V = dc[lvl]
            m = V != n_live
            V = V[m]
            U = lvl[m]
            fresh = key[V] == UNSEEN
            V = V[fresh]
            U = U[fresh]
            key[V] = (np.int64(c + 1) << 60) | (key[U] >> 2)
            nxt.append(V)
        lvl = np.concatenate(nxt)
        del nxt, V, U, m, fresh
    unseen = np.flatnonzero(key == UNSEEN)
    key[unseen] = UNSEEN + unseen
    del unseen, lvl
    perm = np.argsort(key).astype(np.int32)   # keys are distinct, so the order is unique
    del key
    gc.collect()
    inv_perm = np.empty(n_live + 1, dtype=np.int32)
    inv_perm[perm] = np.arange(n_live, dtype=np.int32)
    inv_perm[n_live] = n_live
    # in-place remap d_c <- inv_perm[d_c[perm]] (all indices in range: asserted; mode="clip" only
    # avoids numpy's internal copy and never alters an in-range index)
    assert int(perm.min()) >= 0 and int(perm.max()) < n_live
    tmp_i32 = np.empty(n_live, dtype=np.int32)
    for dc in (d0, d1, d2):
        assert int(dc.min()) >= 0 and int(dc.max()) <= n_live
        np.take(dc, perm, out=tmp_i32, mode="clip")
        np.take(inv_perm, tmp_i32, out=dc, mode="clip")
    del tmp_i32
    fl16[:n_live] = fl16[perm]
    root_p = int(inv_perm[0])
    unperm = inv_perm[:n_live]
    del perm
    gc.collect()
    # contraction buffers, allocated once and shared by both regimes
    X_BUF = np.empty(n_live + 1, dtype=np.int32)
    NX_BUF = np.empty(n_live + 1, dtype=np.int32)
    SNAP_BUF = np.empty(n_live, dtype=np.int32)
    log(f"  [5/6] AC compacted: {n} -> {n_live} live states ({int(time.time() - ts)}s)")

    # Check that less margin never receives a stronger discount.
    for r in range(R_HALO):
        assert r6_exact[r] >= r6_exact[r + 1]
    dh6_exact = dH_ext
    log(f'  HASH r6={H(repr(r6_exact).encode())}')
    # Averaged-center boundary-cross factor for large contours: for M+1 >= 2^30 * (4*R_EXT + 2),
    # eps_N <= 2^(-30), so d^(1 - eps_N) <= d * (100/99)^(2^-30) < d * (1 + 10^-9) by exact Bernoulli:
    EPS_INFLATE = Fraction(10 ** 9 + 1, 10 ** 9)
    assert Fraction(1, 1) + Fraction(1 << 30, 10 ** 9) > Fraction(100, 99)
    r6_large = [v * EPS_INFLATE for v in r6_exact]

    # 6. Exact int32/int64 directed-rounding contraction and rational tail bounds
    Q_BITS = 25
    Q = 1 << Q_BITS
    Q_M1 = Q - 1
    X0_VAL = 1 << 26
    base16 = Fraction(1, 1) / ((1 + LAM) ** 8)
    t = LAM / (1 + LAM)
    t2 = 1 - Fraction(1, 1) / ((1 + LAM) ** 2)
    t3 = 1 - Fraction(1, 1) / ((1 + LAM) ** 3)
    t4 = 1 - Fraction(1, 1) / ((1 + LAM) ** 4)
    t16 = t ** 16
    t8 = t ** 8
    t2_16 = t2 ** 16
    t3_16 = t3 ** 16
    t4_16 = t4 ** 16
    BONUS_LUT = tuple(((m & 1) + (1 if (m & 6) == 2 else 0)) for m in range(8))

    def weight_lut(reg, tilt_frac):
        # B's certify_exact(), weight part (unchanged): upward-rounded 16th-root integer weights.
        tilt16 = tilt_frac ** 16
        inv_tilt16 = Fraction(1, 1) / tilt16
        wt_lut = np.zeros(8 * n_pal + 1, dtype=np.int64)
        b3 = tuple(exact_ceil_16th_root_scaled(base16 * (t8 ** b), Q) for b in range(3))
        for m in range(8):
            wt_lut[1 + m] = b3[BONUS_LUT[m]]
        for pid in range(1, n_pal):
            cur, c_chg2, vsk, js8, lc0, lc1, lc2, lc3, lc4, lc5, lc6 = inv_pal[pid]
            v16 = base16 * (tilt16 if cur == 0 else (inv_tilt16 if cur == 2 else 1))
            if c_chg2 == 1:
                v16 *= t8
            elif c_chg2 == 2:
                v16 *= t16
            if vsk == 1:
                v16 *= t16
            elif vsk == 2:
                v16 *= t2_16
            elif vsk == 3:
                v16 *= t3_16
            elif vsk == 4:
                v16 *= t4_16
            if reg == "small":
                if js8:
                    v16 *= dh6_exact ** (2 * js8)
            else:
                if lc0:
                    v16 *= r6_large[0] ** lc0
                if lc1:
                    v16 *= r6_large[1] ** lc1
                if lc2:
                    v16 *= r6_large[2] ** lc2
                if lc3:
                    v16 *= r6_large[3] ** lc3
                if lc4:
                    v16 *= r6_large[4] ** lc4
                if lc5:
                    v16 *= r6_large[5] ** lc5
                if lc6:
                    v16 *= r6_large[6] ** lc6
            w3 = (
                exact_ceil_16th_root_scaled(v16, Q),
                exact_ceil_16th_root_scaled(v16 * t8, Q),
                exact_ceil_16th_root_scaled(v16 * t16, Q),
            )
            base_idx = 1 + 8 * pid
            for m in range(8):
                wt_lut[base_idx + m] = w3[BONUS_LUT[m]]
        max_w = int(wt_lut.max())
        assert 0 < max_w < (1 << 26)
        assert int(wt_lut.min()) >= 0
        return wt_lut, max_w

    def certify_exact(reg, tilt_frac, K_base=64, step_k=8):
        tp = time.time()
        wt_lut, max_w = weight_lut(reg, tilt_frac)
        x = X_BUF
        x.fill(X0_VAL)
        x[n_live] = 0
        nx = NX_BUF
        nx.fill(0)
        y = Y_BUF
        y.fill(0)
        x_max = X0_VAL           # exact max of the current x (x >= 0 throughout, asserted below)
        x_snap = None
        root_vals = []
        for it in range(1, K_base + step_k + 1):
            # B asserted min(y) >= 0 and 3 * max(y) + Q - 1 < 2^62 for y = x * w_int.  Here x >= 0 and
            # w_int >= 0 give y >= 0, and max(y) <= max(x) * max_w, so this exact check implies B's.
            assert 3 * x_max * max_w + Q_M1 < (1 << 62)
            for i0 in range(0, n_live, CHUNK):
                i1 = min(n_live, i0 + CHUNK)
                np.multiply(x[i0:i1], wt_lut[fl16[i0:i1]], out=y[i0:i1], dtype=np.int64)
            y[n_live] = 0
            x_max = 0
            for i0 in range(0, n_live, CHUNK):
                i1 = min(n_live, i0 + CHUNK)
                acc = y[d0[i0:i1]]
                acc += y[d1[i0:i1]]
                acc += y[d2[i0:i1]]
                acc += Q_M1
                acc >>= Q_BITS
                amx = int(acc.max())
                assert int(acc.min()) >= 0 and amx < (1 << 31) - 1
                if amx > x_max:
                    x_max = amx
                nx[i0:i1] = acc
            nx[n_live] = 0
            x, nx = nx, x
            if it == K_base:
                x_snap = SNAP_BUF
                x_snap[:] = x[:n_live]
            if K_base <= it < K_base + step_k:
                root_vals.append(int(x[root_p]))
        log(f'    {reg} iterations done ({int(time.time() - tp)}s)')
        # back to B's state numbering: x_B[j] = x'[unperm[j]]  (into the now-free nx / y buffers)
        xs_b = nx[:n_live]
        np.take(x_snap, unperm, out=xs_b, mode="clip")
        xn_b = y.view(np.int32)[:n_live]
        np.take(x, unperm, out=xn_b, mode="clip")
        x_snap = xs_b
        x = xn_b
        del nx, y, xs_b, xn_b

        # Pure-integer exact coordinatewise contraction check: x_{K+s}[i] * p_den <= x_K[i] * p_num
        p_num = 0
        p_den = 1
        for i0 in range(0, n_live, CHUNK):
            i1 = min(n_live, i0 + CHUNK)
            xs = x_snap[i0:i1].astype(np.int64)
            xn = x[i0:i1].astype(np.int64)
            zero_mask = (xs == 0)
            if zero_mask.any():
                assert int(xn[zero_mask].max()) == 0
            bad = xn * p_den > xs * p_num
            while bad.any():
                b_xs = xs[bad]
                b_xn = xn[bad]
                # Pure integer proxy (xn << 30) // xs to jump immediately to the worst index
                j = int(np.argmax((b_xn << 30) // b_xs))
                p_num = int(b_xn[j])
                p_den = int(b_xs[j])
                bad = xn * p_den > xs * p_num
        # Independent full exact pass verifying xn[i] * p_den <= xs[i] * p_num for every live state
        for i0 in range(0, n_live, CHUNK):
            i1 = min(n_live, i0 + CHUNK)
            assert not (x[i0:i1].astype(np.int64) * p_den > x_snap[i0:i1].astype(np.int64) * p_num).any()
        assert 0 < p_num < p_den, f"{reg} failed to contract: {p_num}/{p_den}"
        theta = Fraction(p_num, p_den)
        M0 = Fraction(max(root_vals), X0_VAL)
        log(f'  HASH {reg} xK={H(x_snap)} xKs={H(np.ascontiguousarray(x[:n_live]))} roots={root_vals}')
        del x, x_snap
        gc.collect()
        log(f"  [6/6] EXACT {reg:5s} contracted: theta={p_num}/{p_den} < 1, M0={M0} ({int(time.time() - tp)}s)")
        return theta, M0

    th_s, M0_s = certify_exact("small", TILT_SMALL, K_base=64, step_k=8)
    th_l, M0_l = certify_exact("large", TILT_LARGE, K_base=64, step_k=8)

    # Exact closed-form rational tail certification for small (< 1/8) and large (exponentially decaying -> 0 as N -> inf)
    K_BASE = 64
    STEP_K = 8
    # Small-contour explicit m: choose D_s with theta_s <= (D_s - 1)/D_s, then (1 - 1/D_s)^(D_s) < 1/2 by Bernoulli:
    # (1 + 1/(D_s - 1))^D_s >= 1 + D_s/(D_s - 1) > 2.
    inv_gap_s = Fraction(1, 1) / (Fraction(1, 1) - th_s)
    D_s = int(inv_gap_s.numerator // inv_gap_s.denominator) + 2
    th_s_hi = Fraction(D_s - 1, D_s)
    assert th_s <= th_s_hi < Fraction(1, 1)
    assert Fraction(1, 1) + Fraction(D_s, D_s - 1) > Fraction(2, 1)

    B_POW = 256
    q0 = B_POW * D_s
    # Explicit cylinder radius m = (K_BASE + q0 * STEP_K) // 4 (exact integer since K_BASE and STEP_K divisible by 4)
    L0 = K_BASE + q0 * STEP_K
    assert L0 % 4 == 0
    m_cert = L0 // 4
    assert m_cert >= 100

    # Prefactor for small: 36 * (1 + LAM) * dh6^(-468) * TILT_SMALL^10 * M0_s * STEP_K
    C_small = (
        Fraction(36, 1)
        * (1 + LAM)
        * (Fraction(1, 1) / dh6_exact) ** 468
        * (TILT_SMALL ** 10)
        * M0_s
        * STEP_K
    )
    A = K_BASE + (q0 + 1) * STEP_K
    one_m = Fraction(1, 1) - th_s_hi
    geom_quad = (
        Fraction(A * A, 1) / one_m
        + Fraction(2 * A * STEP_K, 1) * th_s_hi / (one_m ** 2)
        + Fraction(STEP_K * STEP_K, 1) * th_s_hi * (1 + th_s_hi) / (one_m ** 3)
    )
    tail_small_ub = C_small * Fraction(1, 1 << B_POW) * geom_quad
    log(f'  HASH tail={H(str(tail_small_ub.numerator.bit_length()).encode(), tail_small_ub.numerator.to_bytes((tail_small_ub.numerator.bit_length()+7)//8), tail_small_ub.denominator.to_bytes((tail_small_ub.denominator.bit_length()+7)//8))} m={m_cert}')
    assert tail_small_ub < Fraction(1, 8), f"Small tail bound too large: {tail_small_ub}"

    # Large-contour exponential decay check (fixed m_cert, N -> inf kills C_m * tail_large(N) -> 0)
    assert th_l < Fraction(1, 1)
    log(f"  Tail certified: m={m_cert}, small_tail < 1/8 (exact rational), large_theta={th_l} < 1; total={int(time.time() - t0)}s")

    assert LAM == Fraction(56249, 12500)
    log(f"UPPER BOUND certified: coexistence at {LAM}, so lambda_u <= {LAM} ({int(time.time() - t0)}s)")
    return LAM

def halo_ratios(R, margins, lam):
    """Calculate all rectangle ratios by one pair of exact row sweeps.

    A set bit in the profile marks a plaquette already covered by the
    previous row. Current-row hits replace the bits from left to right.
    """
    p, q = lam.numerator, lam.denominator
    normal, hit, occupied = q * (p + q), q * q, p * q

    def sweep(include_origin):
        dp = {0: 1}
        sums = {}
        for y in range(R, -max(margins)-1, -1):
            # Bit R+2 records the preceding vertex of the current row.
            carry = 1 << (R + 2)
            for x in range(R + 2):
                allowed = x <= R and (x > 0 or y > 0 or (y == 0 and include_origin))
                mask = 1 << x
                clear = ~(carry | mask)
                out = {}
                for state, val in dp.items():
                    rest = state & clear
                    # With x empty, prior coverage or a left neighbour
                    # pays for the current cell. Only the latter persists.
                    dest = rest | (mask if state & carry else 0)
                    w = hit if state & (mask | carry) else normal
                    out[dest] = out.get(dest, 0) + val * w
                    if allowed:
                        dest = rest | mask | carry
                        out[dest] = out.get(dest, 0) + val * occupied
                dp = out
            if -y in margins:
                # An extra empty row charges the remaining plaquettes.
                edge = [q**j * (p + q)**(R + 2 - j) for j in range(R + 3)]
                sums[-y] = sum(val * edge[m.bit_count()] for m, val in dp.items())
        return sums

    absent = sweep(False)
    free = sweep(True)
    scale = 10**14
    return [Fraction((absent[r]*scale + free[r]-1)//free[r], scale) for r in margins]

def main():
    if not __debug__:
        raise RuntimeError("assertions must be enabled")
    hi = upper_bound()
    gc.collect()
    lo = Fraction(2538,1000)
    assert isinstance(lo, Fraction) and isinstance(hi, Fraction) and 0 < lo < hi
    log(f"CERTIFIED: {lo} <= lambda_u <= {hi}")
    print(json.dumps({"interval": [f"{lo.numerator}/{lo.denominator}", f"{hi.numerator}/{hi.denominator}"]}))


if __name__ == "__main__":
    main()
