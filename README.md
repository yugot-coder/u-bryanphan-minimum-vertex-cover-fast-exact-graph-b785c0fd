# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/yugot-coder/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/yugot-coder/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Built for the [make.fun bounty](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).

Exact minimum vertex cover sizes for a batch of up to 64 undirected graphs
(N <= 40), in pure Python (standard library only). Reads `/input/<id>.in`
and writes one integer per graph to `/output/<id>.out`.

Approach: minimum vertex cover = active vertices - maximum independent set
(MIS), with adjacency as Python integer bitmasks.

- Dense / medium graphs: MCS-style branch and bound for MIS — vertices are
  greedily partitioned into cliques (a colouring of the complement graph),
  giving a per-branch upper bound; branches run from the last clique back,
  seeded by a greedy independent set.
- Sparse graphs: split into connected components; bipartite components are
  solved exactly by Koenig's theorem via maximum matching, leaf-rich sparse
  cores by max-degree branching with leaf reduction, the rest by the same
  clique-cover branch and bound.

Duplicate edges are handled naturally by the bitmask adjacency.
