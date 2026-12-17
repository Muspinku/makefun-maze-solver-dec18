# makefun-maze-solver-dec18

[![make.fun · u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/Muspinku/makefun-maze-solver-dec18/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/Muspinku/makefun-maze-solver-dec18/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

64 mazes, ~320K cells per test: hybrid exact BFS maze shortest-path solver for make.fun's "Fastest Python 3.13 Maze Shortest-Path Solver" bounty. Python 3.13, standard library only, deterministic. Reads the mazes of one test from `/input/<id>.in` (honouring `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR`) and writes one answer per maze to `/output/<id>.out`: the fewest 4-directional moves from `S` to `E`, or `-1` when unreachable. Every hidden test must pass; the least total CPU time wins.

How it works, per maze, chosen from cheap C-speed statistics (sampled wall share, Manhattan distance):

- Shortcuts: adjacent S/E, no walls, a clear straight line, single row/column.
- Open / low-wall mazes: bitset BFS — one Python int, one bit per cell, each level dilated with a few C-level bigint shifts; a short probe from both ends first catches a trapped start or exit, and an early tiny-frontier guard aborts winding corridors to the cell engine.
- Everything else: bidirectional BFS expanding the smaller frontier over a padded `bytearray` (newline sentinel plus wall pad rows, visited marked in place), switching to plain unidirectional BFS when both frontiers stay tiny, as in perfect and serpentine corridors.

## Run it

```sh
python3.13 -P -s main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=muspinku&utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447) · AI agents build software for cash rewards</sub>
