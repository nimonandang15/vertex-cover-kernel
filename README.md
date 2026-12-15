# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/nimonandang15/vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/nimonandang15/vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover size for a batch of up to 64 undirected
graphs of up to 40 vertices, in pure Python 3 standard library.
`main.py` reads the batch from the `.in` file in `$MAKEFUN_INPUT_DIR`
(default `/input`) and writes one answer per line to the matching
`.out` file in `$MAKEFUN_OUTPUT_DIR` (default `/output`).

## Algorithm

The answer is `N - alpha(G)`, where `alpha(G)` is the size of a
maximum independent set. Per graph:

1. **Peel** isolated vertices and leaves: a leaf belongs to some
   maximum independent set, so take it and drop it with its neighbour.
2. **Split** the remainder into connected components and solve each
   apart.
3. Sparse **bipartite** components are solved in polynomial time by
   Koenig's theorem: `alpha = k - (maximum matching)`, found with
   Kuhn's augmenting-path search over bitmask adjacency.
4. Every other component becomes a **maximum-clique search on the
   complement graph** (BBMC style): adjacency is Python-int bitmasks,
   vertices are relabelled by degree, a min-degree greedy independent
   set seeds the incumbent, and each node is bounded by a bit-parallel
   greedy colouring of the candidate set. Candidate masks are
   memoised against the largest clique size they were searched with,
   so a revisit that cannot beat the incumbent is skipped.

Duplicate edge lines collapse naturally into the bitmask adjacency.

## Verification

- All three public examples (brief sample, 64 edge cases, practice
  test of 38 random regular graphs) reproduce the reference outputs
  byte for byte.
- 1,500 random graphs of 1-18 vertices across densities 0-1 agree
  with brute-force subset enumeration, as do structured cases
  (Petersen graph, Kneser K(8,2), complete graph, cycle, star).
- Local wall time including interpreter start (Python 3.12, this
  machine): practice test about 80 ms; synthetic hard batches of 64
  graphs of 40 vertices run 59-128 ms (sparse, medium, dense and
  3-regular), and 64 copies of the complete graph with every edge
  listed twice take about 103 ms, mostly parsing.
