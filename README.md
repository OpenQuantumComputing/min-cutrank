# min-cutrank
This repo contains a scalable metaheuristic for finding graph partitions with minimal cut-rank, a key metric for distributed measurement-based quantum computing. The original algorithm targets bipartitions; the cut-rank machinery, the greedy search and the annealing algorithm now also handle multipartitions, where the nodes are split into two or more subsets. The implementation combines matrix-based cut-rank evaluations with swap heuristics and simulated annealing to balance optimality and runtime on both grid and sparse topologies. Benchmarks and testing utilities demonstrate how the approach scales across graph families and highlight practical trade-offs when tuning annealing schedules. For more details on the bipartition case, see the [paper](./Effective%20Partitioning%20for%20Distributed%20Measurement-Based%20Quantum%20Computing.pdf).

## Cut-rank of a multipartition

Let `A` be the adjacency matrix of the graph, and let the partition consist of the subsets `S_0, S_1, ..., S_{k-1}` (k ≥ 2). The cut-rank of the partition is the sum, over all pairs of subsets, of the rank over GF(2) of the adjacency sub-matrix between them:

```
cut_rank = sum over i < j of rank(A[S_i, S_j])
```

For a bipartition (k = 2) this is the usual cut-rank, `rank(A[S_0, S_1])`. The subsets do not need to cover the whole graph: a node can be left out of every subset, and then it contributes nothing to the cut-rank.

## Graph partitioning algorithm for minimizing cut-rank by matrix investigations

All modules live in the `min_cutrank` package under `src/`.

### Graph

`Graph` (graph.py) holds the graph. Its constructor takes the adjacency matrix as a list of lists of int, like `[[0, 1, 0, 0], [1, 0, 1, 0], [0, 1, 0, 1], [0, 0, 1, 0]]`. The static helpers `Graph.grid_graph(rows, columns)` and `Graph.random_graph(nodes, edge_probability)` build grid and random graphs.

### GraphPartition

`GraphPartition` (graph_partition.py) is the core object for calculating cut-ranks. Its constructor takes the `Graph` and the subsets of the partition, given as a list of at least two disjoint lists of node indices: `[[0, 3], [1, 2]]` is a bipartition, and `[[0, 1], [2], [4, 5]]` is a three-part partition that leaves node 3 out.

The current cut-rank is available as `cut_rank`. The `subsets` member holds the nodes of each subset, and `subset_index` gives, for each node, the index of its subset, or -1 if the node is in no subset. Partition state can be duplicated with `clone()` or copied from another partition of the same graph with `copy(other)`.

For bipartitions, `GraphPartition.fromFlags(graph, subset1_flags, subset2_flags=None)` builds the partition from boolean flags, where element n is True iff node n belongs to that subset. If `subset2_flags` is omitted, the second subset is all nodes not in the first.

### SubMatrix

Internally, a `GraphPartition` keeps one `SubMatrix` (sub_matrix.py) for each pair of subsets `i < j`. A `SubMatrix` maintains the rank of `A[S_i, S_j]` together with an invertible base sub-matrix and the derived matrices used by the swap cut-rank formulas.

A swap between subsets `S_a` and `S_b` only changes the sub-matrices that involve `S_a` or `S_b`, so with k subsets each swap evaluation or update touches 2k - 3 of the k(k-1)/2 sub-matrices.

### Evaluating and applying swaps

swap_rank_calculator.py evaluates swaps of two nodes from different subsets, or of a node in a subset and a node outside all subsets, without applying them:

| Function | Result | Time complexity |
|---|---|---|
| `single_swap_cut_rank_delta(partition, node1, node2)` | Change in cut-rank from swapping two nodes | O(n) per affected sub-matrix |
| `one_to_many_swap_cut_ranks(partition, node, nodes_to_swap, ranks)` | Cut-ranks for swapping one node with each of a set of nodes that all lie in one subset | O(n^2) |
| `all_swap_cut_ranks(partition, nodes1, nodes2, ranks)` | Cut-ranks for all swaps between two sets of nodes, each lying in a single subset | O(n^2) |

`one_to_many_swap_cut_ranks` is faster than calling `single_swap_cut_rank_delta` for every swap.

To apply a swap, call the `apply_swap(node1, node2)` method on the `GraphPartition`. It updates `cut_rank`, the subsets and all affected sub-matrices so that further swap cut-ranks can be calculated, with time complexity O(n^2) per affected sub-matrix.

### Building starting partitions

partition_builder.py has helpers for random starting partitions. `random_partition(graph, portions)` splits a random permutation of the nodes into subsets whose sizes are the given portions of the node count, like `[0.25, 0.25, 0.5]`; if the portions sum to less than 1, the remaining nodes are left out of the partition. For a bipartition, pass two portions, like `[0.5, 0.5]`.

## Annealing algorithm

- Use `cut_rank_annealing_row_formula` from cut_rank_annealing.py to run the annealing algorithm using matrix investigations for the cut-ranks.
- `cut_rank_annealing_direct` runs the same annealing scheme but recomputes each cut-rank by Gaussian elimination; it serves as a reference for timing and correctness.

Both annealing functions work on partitions with any number of subsets. Each sweep visits every node in subset k and considers swapping it with every node in the subsets after k, so each pair of nodes in different subsets is considered once per sweep. A swap that increases the cut-rank by d is accepted with probability exp(-d / temperature), where d can be up to `GraphPartition.max_swap_cut_rank_change()`, i.e. 2(k - 1) for k subsets. For bipartitions this is the original algorithm.

The test programs take the partition sizes with `-p`, as a comma-separated list of portions: `-p 0.1,0.6` gives a three-part partition with portions 0.1, 0.6 and 0.3, and the default `-p 0.5` an even bipartition.

## Programs related to cut-rank calculations (see each file for more information)

The programs are modules in the `min_cutrank` package. Run them from the `src` folder, for example:

```
cd src
python -m min_cutrank.test_annealing -g g5x6 -m gauss,formula
```

### Testing

- unittest_cut_rank.py: Unit tests checking that the swap cut-rank formulas agree with direct Gaussian elimination, for bipartitions, partial partitions (nodes left out) and partitions with three and four subsets. Run with `python -m unittest min_cutrank.unittest_cut_rank`.
- unittest_annealing.py: Regression tests that run each of the programs below with small inputs and fixed random seeds, for bipartitions, 3-partitions and 4-partitions. Each test compares the program's console output, with timings masked, and for the greedy and annealing programs also the final partitions, against reference files in `src/min_cutrank/reference_output`. Run with `python -m unittest min_cutrank.unittest_annealing`.
  If a change in results is intended, regenerate the reference files by running the tests with the environment variable `UPDATE_REFERENCE_OUTPUT=1`, and review the changes to the files before committing them. To regenerate only some files, select the tests with `-k`, for example `python -m unittest -k 4part min_cutrank.unittest_annealing`.
- test_cut_rank.py: Test program for verifying the swap cut-rank formulas and for validating the variables in the GraphPartition object.
- test_annealing.py: Test program for the annealing algorithm.

### Collecting computational results

- compare_grid_annealing.py: Program collecting time measures on the two grid annealing algorithms on NxN grids for a range of N.
- grid_annealing_success.py: Program testing how successful the annealing algorithm is on NxN grids for a range of N. A run counts as a success when it reaches the known minimum cut-rank N, which holds for even bipartitions only; for other partitions only the average cut-rank is reported.
- sparse_annealing.py: Program testing the annealing algorithm on random sparse graphs of N nodes and c/N probability for each edge for given input constant c.

## Results

See [results/overview.txt](./results/overview.txt) for details.
