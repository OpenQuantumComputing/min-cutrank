import numpy as np
import random
from min_cutrank.matrix_tools import copy_matrix, rank_matrix_positions
from min_cutrank.swap_rank_calculator import one_to_many_swap_cut_ranks

from min_cutrank.graph_partition import GraphPartition

# The annealing sweeps visit each node in subset k in turn, and consider swapping it with every node
# in the subsets l > k, so that each pair of nodes in different subsets is considered once per sweep.
# The swap giving the lowest cut-rank is applied if it does not increase the cut-rank, or otherwise
# with a probability exp(-increase / temperature).


def cut_rank_annealing_direct(partition : GraphPartition, temperatures, log: bool) -> None:
    """Runs simulated annealing on the partition, calculating every candidate cut-rank by Gauss-Jordan elimination."""

    subsets = [s[:] for s in partition.subsets]
    cut_rank = partition.cut_rank

    if log:
        print(f"Starting with cut-rank {cut_rank}")

    for temp in temperatures:
        limits = _acceptance_limits(partition, temp)

        for k, rows in enumerate(subsets):
            candidates = _swap_candidates(subsets, k)
            if len(candidates) == 0:
                continue

            for i in range(len(rows)):
                ranks = []
                for l, j in candidates:
                    cols = subsets[l]
                    rows[i], cols[j] = cols[j], rows[i]
                    ranks.append(_direct_cut_rank(partition, subsets))
                    rows[i], cols[j] = cols[j], rows[i]

                min_cutrank = min(ranks)
                if min_cutrank <= cut_rank or random.random() < limits[min_cutrank - cut_rank - 1]:
                    l, j = random.choice([c for c, rank in zip(candidates, ranks) if rank == min_cutrank])
                    cols = subsets[l]
                    partition.apply_swap(rows[i], cols[j])
                    rows[i], cols[j] = cols[j], rows[i]
                    cut_rank = min_cutrank

        if log:
            print(f"Cut-rank is {cut_rank} after sweep with temperature {temp}")


def cut_rank_annealing_row_formula(partition : GraphPartition, temperatures, log: bool) -> None:
    """Runs simulated annealing on the partition, calculating the candidate cut-ranks for each node by 'one_to_many_swap_cut_ranks'."""

    subsets = [s[:] for s in partition.subsets]
    node_ranks = [-1] * partition.graph.nmb_nodes
    cut_rank = partition.cut_rank
    if log:
        print(f"Starting with cut-rank {cut_rank}")

    for temp in temperatures:
        limits = _acceptance_limits(partition, temp)

        for k, rows in enumerate(subsets):
            candidates = _swap_candidates(subsets, k)
            if len(candidates) == 0:
                continue
            target_subsets = sorted(set(l for l, _ in candidates))

            for i in range(len(rows)):
                row = rows[i]
                for n in partition.graph.nodes:
                    node_ranks[n] = -1
                for l in target_subsets:
                    one_to_many_swap_cut_ranks(partition, row, subsets[l], node_ranks)
                ranks = [node_ranks[subsets[l][j]] for l, j in candidates]

                min_cutrank = min(ranks)
                if min_cutrank <= cut_rank or random.random() < limits[min_cutrank - cut_rank - 1]:
                    l, j = random.choice([c for c, rank in zip(candidates, ranks) if rank == min_cutrank])
                    cols = subsets[l]
                    partition.apply_swap(row, cols[j])
                    rows[i], cols[j] = cols[j], rows[i]
                    cut_rank = min_cutrank

                if partition.cut_rank != cut_rank:
                    raise Exception("Partition cut-rank does not fit with directly calculated rank")

        if log:
            print(f"Cut-rank is {cut_rank} after sweep with temperature {temp}")


def _swap_candidates(subsets : list[list[int]], k : int) -> list[tuple[int, int]]:
    """Returns the positions (l, j), meaning subsets[l][j], of the nodes that nodes in subsets[k] may be swapped with: all nodes in subsets after k."""
    return [(l, j) for l in range(k + 1, len(subsets)) for j in range(len(subsets[l]))]


def _acceptance_limits(partition : GraphPartition, temp : float) -> list[float]:
    """Returns the probabilities of accepting a cut-rank increase of 1, 2, ... up to the maximum possible change by a swap."""
    return [np.exp(-delta / temp) for delta in range(1, partition.max_swap_cut_rank_change() + 1)]


def _direct_cut_rank(partition : GraphPartition, subsets : list[list[int]]) -> int:
    """Calculates the cut-rank of the given subsets of the partition's graph by Gauss-Jordan elimination."""
    cut_rank = 0
    for k, rows in enumerate(subsets):
        for cols in subsets[k + 1:]:
            copy_matrix(partition.graph.adjacencies, partition.buffer, rows, cols)
            base_rows, _ = rank_matrix_positions(partition.buffer, rows, cols)
            cut_rank += len(base_rows)
    return cut_rank
