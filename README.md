[![make.fun · u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/oy-builds/maze-solver-20261218/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/oy-builds/maze-solver-20261218/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

# Fastest Python 3.13 Maze Shortest-Path Solver

Entry for the make.fun bounty
[u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447](https://make.fun/c/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447):
read the mazes in the single `.in` file in `/input` (mazes separated by
one empty line) and write, per maze, the fewest 4-directional moves
from `S` to `E`, or `-1` when unreachable, to the matching `.out` file
in `/output`. The program is `main.py` at the repository root, Python
3.13 standard library only, run as `python3 -P -s main.py`.

## Method

Three exact solvers, chosen per maze by cheap C-speed measurements
(size, wall count, horizontal-run count):

1. **Monotone-path shortcut** (larger, not-too-dense mazes): if a path
   using only moves toward `E` exists, the answer is exactly the
   Manhattan distance. Tested with a row-at-a-time bitset DP — each row
   one big integer, one byte per cell, within-row reachability flooded
   by doubling shifts masked so a flood cannot jump over a wall. Open
   grids, pillar lattices, rooms and lightly walled random mazes
   usually have such a path; the DP costs a few milliseconds where a
   cell-by-cell BFS would visit half the grid.
2. **Segment graph** (few long horizontal open runs, e.g. serpentine
   corridors or a wall splitting the grid): Dijkstra over portal
   columns of each run — run ends, `S`/`E` columns, and overlap ends
   with runs above/below — with edges along a run weighted by column
   distance and row changes weighted 1.
3. **Bidirectional BFS** (everything else): one whole level at a time,
   always expanding the smaller frontier (with hysteresis, so a
   no-path maze exhausts one component instead of growing both balls).
   The maze bytes are used almost as-is — newline separators act as
   wall cells so moves never wrap between rows, and one synthetic wall
   row above and below stops vertical moves leaving the grid — so
   neighbours are plain index offsets with no bounds checks, and
   visited cells are stamped in the byte grid itself.

Trivial cases (adjacent `S`/`E`, no walls) are answered directly.
Output is deterministic: same input bytes, same output bytes.

## Local check

```
python3 -P -s main.py <input.in> [output.out]
```

With no arguments it reads `/input/<id>.in` and writes
`/output/<id>.out`, as the grader runs it.
