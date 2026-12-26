import sys, os, base64, lzma
sys.setrecursionlimit(10000)

# Optimal 15-puzzle solver: IDA* with a transposition table, guided by
# additive (disjoint) pattern databases. Tiles are partitioned 6-6-3
# (left half / right half / bottom row); the same partition read on the
# transposed board gives a second bound, and the heuristic is the max.
# The right-half group is the mirror image of the left-half group, so one
# precomputed 6-tile table (data.txt, line 1) serves both, plus a small
# 3-tile table (line 2). Tables store, for each placement of the group
# tiles, (pattern-database value - Manhattan sum of the group), indexed by
# the packed tile positions (4 bits each); the heuristic is therefore
# Manhattan total + sum of group deltas. The pattern-database value is the
# minimum number of group-tile moves to bring the group home with blank
# moves through non-group tiles free, minimised over the blank start cell,
# which makes the sum over disjoint groups admissible.

NEIGH = []
for _i in range(16):
    _r, _c = divmod(_i, 4)
    _ns = []
    if _r > 0: _ns.append(_i - 4)
    if _r < 3: _ns.append(_i + 4)
    if _c > 0: _ns.append(_i - 1)
    if _c < 3: _ns.append(_i + 1)
    NEIGH.append(tuple(_ns))
ID = list(range(16))
MIRR = [(i // 4) * 4 + (3 - i % 4) for i in range(16)]
TRANS = [(i % 4) * 4 + i // 4 for i in range(16)]
MTRANS = [MIRR[TRANS[i]] for i in range(16)]
MD = [[0] * 16 for _ in range(16)]
for _t in range(1, 16):
    for _p in range(16):
        MD[_t][_p] = abs(_p // 4 - (_t - 1) // 4) + abs(_p % 4 - (_t - 1) % 4)
MDF = [MD[t][p] for t in range(16) for p in range(16)]

def _load_tables():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data.txt")
    with open(path, "rb") as fh:
        lines = fh.read().split()
    t6 = lzma.decompress(base64.b64decode(lines[0]))
    t3 = lzma.decompress(base64.b64decode(lines[1]))
    return t6, t3

T6, T3 = _load_tables()
# readings: list of groups (tiles in table order, table, position transform)
READINGS = [
    [([1, 2, 5, 6, 9, 10], T6, ID), ([4, 3, 8, 7, 12, 11], T6, MIRR),
     ([13, 14, 15], T3, ID)],
    [([1, 5, 2, 6, 3, 7], T6, TRANS), ([13, 9, 14, 10, 15, 11], T6, MTRANS),
     ([4, 8, 12], T3, TRANS)],
]
# flat per-tile info for each reading
G0 = [0] * 16; MSK0 = [0] * 16; TAB0 = [None] * 16; VAL0 = [None] * 16
G1 = [0] * 16; MSK1 = [0] * 16; TAB1 = [None] * 16; VAL1 = [None] * 16
for _ri, _reading in enumerate(READINGS):
    for _gi, (_tiles, _tab, _tr) in enumerate(_reading):
        for _i, _t in enumerate(_tiles):
            _sh = 4 * _i
            if _ri == 0:
                G0[_t] = _gi; MSK0[_t] = ~(15 << _sh); TAB0[_t] = _tab
                VAL0[_t] = [_tr[b] << _sh for b in range(16)]
            else:
                G1[_t] = _gi; MSK1[_t] = ~(15 << _sh); TAB1[_t] = _tab
                VAL1[_t] = [_tr[b] << _sh for b in range(16)]

class _Found(Exception):
    pass

def solve(board0):
    board = list(board0)
    pos = [0] * 16
    for i, t in enumerate(board):
        pos[t] = i
    blank = pos[0]
    md = 0
    for t in range(1, 16):
        md += MD[t][pos[t]]
    if md == 0:
        return 0
    p0 = [0, 0, 0]; p1 = [0, 0, 0]; d = [0, 0]
    for ri, reading in enumerate(READINGS):
        pk = p0 if ri == 0 else p1
        for gi, (tiles, tab, tr) in enumerate(reading):
            v = 0
            for i, t in enumerate(tiles):
                v |= tr[pos[t]] << (4 * i)
            pk[gi] = v
            d[ri] += tab[v]
    bound = md + (d[0] if d[0] > d[1] else d[1])
    answer = [0]
    tt = {}
    ttget = tt.get
    state0 = 0
    for i, t in enumerate(board):
        state0 |= t << (4 * i)

    def dfs(g, prev, blank, md, d0, d1, state):
        lb = ttget(state)
        if lb is not None and g + lb > bound:
            return g + lb
        children = []
        app = children.append
        for nb in NEIGH[blank]:
            if nb == prev:
                continue
            t = board[nb]
            base = t << 4
            nmd = md + MDF[base + blank] - MDF[base + nb]
            g0 = G0[t]; old0 = p0[g0]
            new0 = (old0 & MSK0[t]) | VAL0[t][blank]
            tab0 = TAB0[t]
            nd0 = d0 - tab0[old0] + tab0[new0]
            g1 = G1[t]; old1 = p1[g1]
            new1 = (old1 & MSK1[t]) | VAL1[t][blank]
            tab1 = TAB1[t]
            nd1 = d1 - tab1[old1] + tab1[new1]
            app((g + 1 + nmd + (nd0 if nd0 > nd1 else nd1),
                 nb, t, nmd, nd0, nd1, new0, new1))
        children.sort()
        min_next = 999
        for f, nb, t, nmd, nd0, nd1, new0, new1 in children:
            if f > bound:
                if f < min_next:
                    min_next = f
                continue
            if nmd == 0:
                answer[0] = g + 1
                raise _Found
            g0 = G0[t]; g1 = G1[t]
            old0 = p0[g0]; old1 = p1[g1]
            p0[g0] = new0; p1[g1] = new1
            board[blank] = t; board[nb] = 0
            r = dfs(g + 1, blank, nb, nmd, nd0, nd1,
                    state ^ (t << (nb << 2)) ^ (t << (blank << 2)))
            p0[g0] = old0; p1[g1] = old1
            board[blank] = 0; board[nb] = t
            if r < min_next:
                min_next = r
        if min_next < 999:
            newlb = min_next - g
            if ttget(state, 0) < newlb:
                tt[state] = newlb
        return min_next

    while True:
        try:
            bound = dfs(0, -1, blank, md, d[0], d[1], state0)
        except _Found:
            return answer[0]

def main():
    nums = list(map(int, sys.stdin.buffer.read().split()))
    out = []
    for i in range(0, len(nums) - 15, 16):
        out.append(str(solve(nums[i:i + 16])))
    if out:
        sys.stdout.write("\n".join(out) + "\n")

if __name__ == "__main__":
    main()
