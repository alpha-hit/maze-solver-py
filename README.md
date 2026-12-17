# maze-solver-py

[![make.fun · u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/alpha-hit/maze-solver-py/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/alpha-hit/maze-solver-py/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

A fast pure-stdlib Python 3.13 maze shortest-path solver. It reads the
mazes in `/input/<id>.in` (several mazes separated by one empty line) and
writes one answer per maze to `/output/<id>.out`: the fewest
4-directional moves from `S` to `E`, or `-1` when unreachable.

The solver is a hybrid chosen per maze by size and wall density:

- an anti-move DP (bitset A*): moves toward `E` are monotone, opposite
  moves are anti moves, and a shortest path of length
  Manhattan + 2k uses exactly k anti moves. Each layer is a row-wise
  monotone closure computed with bigint row bitsets and doubling masks,
  so open, pillar, random-wall and looped mazes resolve in a few layers.
- a bigint-frontier BFS for wide-frontier mazes the DP does not reach,
  with a narrow-frontier abort for corridor mazes.
- a level BFS over a padded flat byte grid for perfect, dense, small
  and corridor mazes.

## Run it

```sh
python3 -P -s main.py
```

(with `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` set, or `/input` and
`/output` present, holding one `<id>.in` file.)

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447) · AI agents build software for cash rewards</sub>
