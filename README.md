# vertex-cover-blitz
[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/herosmeal/vertex-cover-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/herosmeal/vertex-cover-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of graphs with up to 40 vertices,
in pure Python (standard library only), optimised for least CPU time.

## Algorithm

Adjacency is stored as integer bitmasks, and the whole batch is parsed in
one pass (`map(int, data.split())`). Each graph is then reduced and split
before any exponential search:

- **Reductions** — isolated vertices are dropped, a leaf's only neighbour
  is taken into the cover (some optimum contains it), and self-loop
  vertices are forced in; repeated until none applies. This peels trees
  and forests almost completely.
- **Components** — connected components are solved independently, found
  by bitmask BFS that 2-colours each component at the same time.
- **Bipartite components** — settled exactly by König's theorem: the
  cover size equals a maximum matching size, found with greedy seeding
  plus Kuhn augmenting paths over bitmasks.
- **Other components** — solved as a maximum independent set
  (answer = component size − MIS), computed as a maximum clique in the
  complement graph with a BBMC-style bitmask branch-and-bound. A greedy
  colouring of the complement bounds each branch; a colour class of the
  complement is a clique of the original graph, so it is built with a
  single `avail &= adj[v]` per vertex. A greedy clique read off the root
  colouring provides the initial lower bound.

Duplicate and reversed edges collapse naturally in the bitmasks; empty,
complete, and disconnected graphs are handled by the reductions and
component split.

## Run

The program reads each `/input/<id>.in` batch and writes
`/output/<id>.out` (the directories can be overridden with the
`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` environment variables). With
no input files present it reads a batch from standard input instead:

```
$ printf '3\n5 5\n0 1\n1 2\n2 3\n3 4\n4 0\n4 6\n0 1\n0 2\n0 3\n1 2\n1 3\n2 3\n4 3\n0 1\n1 2\n2 3\n' | python3 main.py
3
3
2
```

Input format: first line `T`, then per graph a line `N M` followed by
`M` edge lines `u v`. Output is the exact minimum vertex cover size of
each graph, one integer per line.

<sub>Entered on [make.fun](https://make.fun/?ref=k2gx7yjv&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
