# Minimum Vertex Cover — Fast Exact Solver

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Gyokuen01/vc-v3-entry/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Gyokuen01/vc-v3-entry/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Entry for the make.fun bounty
[Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).

`main.py` computes the exact size of a minimum vertex cover for every
graph in a batch and writes one integer per line. It uses only the
Python standard library.

## How it runs

- In grading it reads the batch from `/input/<id>.in` and writes the
  answers to `/output/<id>.out` (the `MAKEFUN_INPUT_DIR` and
  `MAKEFUN_OUTPUT_DIR` environment variables override those folders).
- Without an input folder it reads the batch from stdin, which is how
  the public sample is checked: first line `T`, then per graph an
  `N M` line followed by `M` edge lines `u v`.

## Algorithm

Adjacency is kept as Python integer bitmasks and each graph is split
into connected components. A kernel step takes isolated vertices and
leaves into a maximum independent set. Bipartite components are then
finished in polynomial time through Koenig's theorem: the minimum
cover size equals the maximum matching size, found with
Hopcroft-Karp. Every remaining component is solved as a maximum
clique problem on the complement graph, using a Tomita-style branch
and bound whose bound comes from greedy colouring of the candidate
set; the cover size is the vertex count minus the independence
number. Duplicate edges and isolated vertices do not affect the
answer.
