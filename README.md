# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/meviusorg5799/vertex-cover-20261214/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/meviusorg5799/vertex-cover-20261214/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover size for batches of up to 64 graphs of up to
40 vertices. `main.py` (Python 3.13, standard library only) reads the
only file in `MAKEFUN_INPUT_DIR` (fallback `/input`) and writes the
same basename with a `.out` extension into `MAKEFUN_OUTPUT_DIR`
(fallback `/output`), one integer per graph.

## Algorithm

Adjacency is stored as Python-int bitmasks; vertex ids are never
remapped, and duplicate edges collapse into the masks. Identical
graphs within a batch are answered from a cache. Each graph is routed
by average degree:

- **Sparse — branch-and-reduce** on the cover itself: isolated-vertex
  and leaf stripping, degree-2 folding (the triangle rule, and folding
  the two neighbours of a degree-2 vertex into one vertex with
  `tau(G) = tau(G') + 1`), component splitting, a greedy
  maximal-matching lower bound, and branching on a maximum-degree
  vertex (take it, or take all of its neighbours).
- **Medium sparse — bipartite check first.** If the graph is
  bipartite, Koenig's theorem gives the answer as the size of a
  maximum matching (Kuhn augmenting paths).
- **Otherwise — maximum clique on the complement** (cover size is
  `|V| - alpha`), using a Tomita MCQ branch-and-bound whose greedy
  colouring bound is a clique-cover bound on the original graph.
  The incumbent is seeded by a greedy independent set (dynamic
  min-degree, or static degree order on dense graphs), and candidate
  sets that are already cliques in the complement are closed without
  recursing.

## Benchmarks

Measured locally (Python 3.12, shared/throttled CPU, so absolute times
are pessimistic; in-process solve time, min of repeated runs):

- Practice batch (38 regular graphs, degrees 3–13): ~49 ms solve,
  all answers matching the reference.
- Public examples ex1/ex2: exact match, ~0.03 ms / ~2.8 ms solve.
- Synthetic 64×40-vertex batches, full subprocess runs: dense
  (p = 0.5–0.95), medium (p = 0.12–0.35), random-regular-like,
  bipartite, tree, planted-cover and Paley-37 batches all finish in
  roughly 65–215 ms wall including interpreter start on this machine.

Correctness was checked against brute force on 4,200 random small
graphs (n ≤ 13, densities 0–1) and by cross-checking the independent
branch-and-reduce and complement-MCQ solvers against each other on
400 random 40-vertex graphs, with no mismatches. Two runs on the
practice batch produce byte-identical output.

## License

MIT — see `LICENSE`. SPDX-License-Identifier: MIT
