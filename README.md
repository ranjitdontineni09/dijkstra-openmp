# Parallel Dijkstra (OpenMP)

Single-source shortest paths on a weighted undirected graph.
The source defaults to node 0. Unreachable nodes print as INF.

## Build

Linux:

```bash
make
```

macOS (Apple clang needs libomp):

```bash
brew install libomp
make
```

This builds `dijkstra_openmp` and `graph_generator`.

## Run

```bash
./dijkstra_openmp <graph_file> [source] [threads]
```

Examples:

```bash
./dijkstra_openmp graphs/sample_5.txt
./dijkstra_openmp graphs/sample_5.txt 0 4
./dijkstra_openmp graphs/weighted_1000_10000.txt 0 4
```

Output:

```text
Shortest distances from node 0:
Node 0: 0
Node 1: 7
Node 2: 3
Node 3: 13
Node 4: 7
```

To print the algorithm time on stderr (not part of the required output):

```bash
DIJKSTRA_TIME=1 ./dijkstra_openmp graphs/weighted_80000_160000.txt 0 4
```

## Graph file

```text
num_nodes num_edges
u v weight
```

Nodes are numbered from 0. The graph is undirected, so each line is one edge in both directions. Weights are nonnegative.

Make a test graph with the provided generator:

```bash
./graph_generator 1000 5000 10 graphs/weighted_1000_5000.txt
```

Arguments are `num_nodes num_edges max_weight output_file`.

## What is in this folder

- `dijkstra_openmp.c` — sequential and parallel Dijkstra
- `report.pdf` — strategy, timings, and what limited the speedup
- `graphs/` — the graphs used for the timings
- `graph_generator.c` — the generator from the assignment
- `Makefile`
