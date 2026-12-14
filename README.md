# u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/androyesfernandez/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/androyesfernandez/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of small graphs (N <= 40), written
for speed in pure Python. The input batch is parsed at C level (the
`_json` scanner over a translated byte stream, with a `split`/`map`
fallback), adjacency is stored as integer bitmasks so duplicate edges
cost nothing, and trivial graphs (M = 0 or 1) are answered without
building adjacency at all.

Each graph is split into connected components with a bitmask BFS that
also 2-colours the component and accumulates its degree sum.
Bipartite components are solved exactly by maximum matching
(Koenig's theorem: greedy matching first, then Kuhn augmentations).
Sparse non-bipartite components (average degree <= 4.25) go to a lean
branch-and-reduce maximum-independent-set search with degree 0/1/2
reductions, including triangle removal and degree-2 folding, branching
on a maximum-degree vertex. Denser non-bipartite components go to a
Tomita-style maximum-clique search on the complement graph, where the
greedy colouring bound is computed directly on the original adjacency
(a colour class of the complement is a clique of the original), seeded
with a greedy independent-set lower bound. The cover number is
n - alpha per component outside the bipartite case, and component
answers add up. The answer is always exact; there is no heuristic
approximation anywhere.

## Run it

The program reads the single `.in` file from `$MAKEFUN_INPUT_DIR`
(default `/input`) and writes `<name>.out` to `$MAKEFUN_OUTPUT_DIR`
(default `/output`), one integer per graph in input order:

```sh
MAKEFUN_INPUT_DIR=input MAKEFUN_OUTPUT_DIR=output python3 -P -s main.py
```

Python 3 standard library only, no network.

---

Built for [make.fun](https://make.fun/r/ktpzxevq) — exact solvers,
benchmarked against the leaderboard.
