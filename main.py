"""Fastest maze shortest-path solver.

Reads the single .in file in /input (mazes separated by one empty line),
writes one answer per maze to the matching .out file in /output: the
fewest 4-directional moves from S to E, or -1 when unreachable.

Method: bidirectional breadth-first search, one whole level at a time,
always expanding the smaller frontier. The maze bytes are used almost
as-is: rows keep their newline separators, which act as wall cells, so
left/right moves can never wrap to another row, and one synthetic wall
row above and below stops vertical moves leaving the grid. Neighbours
are therefore plain index offsets (+-1, +-stride) with no bounds checks.
Visited cells are stamped in the byte grid itself (1 for the S side,
2 for the E side); walls, newlines and own-side stamps are all <= 35
while unvisited open cells ('.', 'S', 'E') are > 35.

Meeting correctness with unbalanced expansion: the first time an
expanding frontier touches a cell stamped by the other side, that cell
must still be in the other side's current frontier (an interior cell
would have all neighbours stamped by its own side, or the meeting
would have been detected when it was expanded). So the answer is
(expanding depth + 1) + (other frontier depth), exactly.

Shortcut: when a path using only moves toward E exists, the answer is
exactly the Manhattan distance. That is tested first on larger,
not-too-dense mazes with a row-at-a-time bitset DP (each row one big
integer, one byte per cell; within-row reachability is flooded by
doubling shifts masked so a flood cannot jump over a wall). Open
grids, pillar lattices, rooms and lightly walled random mazes usually
have such a path, and the DP costs a few milliseconds where the BFS
would visit half the grid cell by cell in Python.

Second shortcut: mazes whose open cells form few long horizontal runs
(serpentine corridors, a wall splitting the grid) are solved exactly
on a segment graph instead: nodes are portal columns of each run
(its ends, S/E columns, and overlap ends with runs above/below),
edges run along a run weighted by column distance and between rows
weighted 1, and Dijkstra over that small graph gives the answer.
"""

import os
import sys

# '.'/'S'/'E' -> 1, newline kept, everything else -> 0.
_TRANS = bytes(1 if i in (46, 83, 69) else (10 if i == 10 else 0)
               for i in range(256))


def _monotone(maze, cols, sr, sc, er, ec):
    """True iff S can reach E moving only toward E (Manhattan path)."""
    rows = maze.translate(_TRANS).split(b"\n")
    if ec >= sc:
        colmask = int.from_bytes(b"\x01" * (ec + 1), "little")
    else:
        colmask = int.from_bytes(b"\x00" * ec + b"\x01" * (cols - ec),
                                 "little")
    shifts = []
    k = 8
    while k < 8 * cols:
        shifts.append(k)
        k *= 2
    right = ec >= sc
    x = 1 << (8 * ec)
    step = 1 if sr > er else -1
    r = er
    while True:
        open_row = int.from_bytes(rows[r], "little") & colmask
        x &= open_row
        if not x:
            return False
        # Flood x along its open segment toward sc, doubling the reach
        # each stage; mask M keeps the flood from jumping over walls.
        m = open_row
        for k in shifts:
            prev = x
            if right:
                x |= (x >> k) & m
                m &= m >> k
            else:
                x |= (x << k) & m
                m &= m << k
            if x == prev or not m:
                break
        if r == sr:
            return bool(x >> (8 * sc) & 1)
        r += step


def _segment_solve(maze, stride, sr, sc, er, ec):
    """Exact shortest path via Dijkstra over horizontal open runs."""
    import heapq
    import re

    segs = []  # [row, first_col, last_col]
    rows = {}
    for m in re.finditer(rb"[^#\n]+", maze):
        r, c1 = divmod(m.start(), stride)
        rows.setdefault(r, []).append(len(segs))
        segs.append([r, c1, c1 + (m.end() - m.start()) - 1])
    portals = [{c1, c2} for _, c1, c2 in segs]
    start_seg = end_seg = None
    for i, (r, c1, c2) in enumerate(segs):
        if r == sr and c1 <= sc <= c2:
            start_seg = i
            portals[i].add(sc)
        if r == er and c1 <= ec <= c2:
            end_seg = i
            portals[i].add(ec)
    overlaps = []  # (seg, seg_below, first_overlap_col, last_overlap_col)
    for r, ids in rows.items():
        below = rows.get(r + 1)
        if not below:
            continue
        i = j = 0
        while i < len(ids) and j < len(below):
            _, a1, a2 = segs[ids[i]]
            _, b1, b2 = segs[below[j]]
            a = a1 if a1 > b1 else b1
            b = a2 if a2 < b2 else b2
            if a <= b:
                overlaps.append((ids[i], below[j], a, b))
                portals[ids[i]].add(a)
                portals[ids[i]].add(b)
                portals[below[j]].add(a)
                portals[below[j]].add(b)
            if a2 < b2:
                i += 1
            else:
                j += 1
    # A row change may happen at an overlap end or at any portal column
    # inside the overlap (an entry point from another row, S or E).
    vedges = []
    for i, j, a, b in overlaps:
        cols_x = {a, b}
        for p in portals[i]:
            if a <= p <= b:
                cols_x.add(p)
        for p in portals[j]:
            if a <= p <= b:
                cols_x.add(p)
        for p in cols_x:
            portals[i].add(p)
            portals[j].add(p)
            vedges.append((i, j, p))
    index = {}
    adj = []
    for i, ps in enumerate(portals):
        prev = None
        for p in sorted(ps):
            index[(i, p)] = len(adj)
            adj.append([])
            if prev is not None:
                u = index[(i, prev)]
                v = index[(i, p)]
                adj[u].append((v, p - prev))
                adj[v].append((u, p - prev))
            prev = p
    for i, j, p in vedges:
        u = index[(i, p)]
        v = index[(j, p)]
        adj[u].append((v, 1))
        adj[v].append((u, 1))
    src = index[(start_seg, sc)]
    dst = index[(end_seg, ec)]
    dist = [-1] * len(adj)
    dist[src] = 0
    pq = [(0, src)]
    while pq:
        d, u = heapq.heappop(pq)
        if d != dist[u]:
            continue
        if u == dst:
            return d
        for v, w in adj[u]:
            nd = d + w
            if dist[v] < 0 or nd < dist[v]:
                dist[v] = nd
                heapq.heappush(pq, (nd, v))
    return -1


def solve(maze):
    """Shortest S->E path length in one maze (bytes, no trailing LF)."""
    nl = maze.find(10)
    cols = len(maze) if nl < 0 else nl
    stride = cols + 1
    s = maze.find(83)  # 'S'
    e = maze.find(69)  # 'E'
    sr, sc = divmod(s, stride)
    er, ec = divmod(e, stride)
    manhattan = abs(sr - er) + abs(sc - ec)
    if manhattan == 1:
        return 1
    walls = maze.count(35)
    if walls == 0:  # no walls: Manhattan distance is achievable
        return manhattan
    if (len(maze) >= 8000 and walls * 20 <= len(maze) * 9
            and cols <= 20000 and abs(er - sr) <= 2500):
        if _monotone(maze, cols, sr, sc, er, ec):
            return manhattan
    if len(maze) >= 30000 and walls * 20 <= len(maze) * 9:
        t = maze.translate(_TRANS)
        runs = (t.count(b"\x00\x01") + t.count(b"\n\x01")
                + (1 if t[:1] == b"\x01" else 0))
        if runs <= 3000:
            return _segment_solve(maze, stride, sr, sc, er, ec)

    wall_row = b"#" * cols + b"\n"
    grid = bytearray(wall_row)
    grid += maze
    grid += b"\n"
    grid += wall_row
    s += stride
    e += stride
    grid[s] = 1
    grid[e] = 2

    fa = [s]
    fb = [e]
    da = 0
    db = 0
    ma = 1
    mb = 2
    g = grid
    w = stride
    while fa and fb:
        # Expand the smaller frontier, with hysteresis: switching sides
        # only when the other frontier is clearly smaller keeps one
        # side committed in no-path mazes, where exhausting a single
        # component is enough, instead of growing both balls.
        if len(fb) * 10 < len(fa) * 7:
            fa, fb = fb, fa
            da, db = db, da
            ma, mb = mb, ma
        da += 1
        nf = []
        append = nf.append
        for u in fa:
            n = u + 1
            v = g[n]
            if v > 35:
                g[n] = ma
                append(n)
            elif v == mb:
                return da + db
            n = u - 1
            v = g[n]
            if v > 35:
                g[n] = ma
                append(n)
            elif v == mb:
                return da + db
            n = u + w
            v = g[n]
            if v > 35:
                g[n] = ma
                append(n)
            elif v == mb:
                return da + db
            n = u - w
            v = g[n]
            if v > 35:
                g[n] = ma
                append(n)
            elif v == mb:
                return da + db
        fa = nf
    return -1


def main():
    argv = sys.argv
    if len(argv) > 1:  # local testing: main.py in_file [out_file]
        with open(argv[1], "rb") as f:
            data = f.read()
        out = "\n".join(str(solve(m)) for m in data.rstrip(b"\n").split(b"\n\n"))
        out += "\n"
        if len(argv) > 2:
            with open(argv[2], "w") as f:
                f.write(out)
        else:
            sys.stdout.write(out)
        return
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = [n for n in os.listdir(in_dir) if n.endswith(".in")][0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    out = "\n".join(str(solve(m)) for m in data.rstrip(b"\n").split(b"\n\n"))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
        f.write(out + "\n")


if __name__ == "__main__":
    main()
