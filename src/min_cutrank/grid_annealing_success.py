import numpy as np
import sys
import getopt
import random
import time
from min_cutrank.graph import Graph
from min_cutrank.test_tools import parse_int, parse_int_opt, temperatures_from_description, parse_portions
from min_cutrank.partition_builder import random_partition
from min_cutrank.graph_partition import GraphPartition
from min_cutrank.cut_rank_annealing import cut_rank_annealing_row_formula


def grid_annealing_success(opt_arguments: list[str]) -> None:
    """
    Program testing how successful the annealing algorithgm is on NxN grids for a range of N.

    For each N, the annealing algorithm is run on a specific number of NxN grids with a random partition. For these algorithm runs, the average final cut-rank, the number of times the final cut-rank reaches the known optimal value N,
    and the total time spent on building and running the algorithm for all the NxN grids are collected.
    The optimal value N is only known for even bipartitions, where the two subsets differ in size by at most 1. For other partitions,
    the number of successes is not counted, and is reported as '-' in the output file.
    The result is stored on an output file if given.

    Parameters:
    -s N        The random seed. If omited, no seed is set for the random function. Random numbers are used to select the initial graph partitions, and to select which swaps to apply during the annealing algorithm.
    -r Range    The range of N for the NxN grids tested
    -n Samples  The number of NxN grids to run the algorithm on for each N.
    -p P1,P2,.. The sizes of the partition sets as portions of the number of all nodes, see 'parse_portions'.
                If the portions sum to less than 1, a last set gets the rest, e.g. '0.1,0.6' gives a tripartition
                with portions 0.1, 0.6 and 0.3. Default is 0.5, i.e. an even bipartition.
    -t Temp     The temperature setup. See 'temperatures_from_description'. Default is '1e0.1s10', i.e. 10 temperatures on a linear range from 1.0 to 0.1
    -o Outfile  The path to the output file. If absent, not output is written to file.
    """

    seed = None

    range_limits = []
    set_portions = [0.5, 0.5]
    temperatures = np.linspace(1.0, 0.1, 10)
    samples = -1
    file_path_out = None

    options = "s:r:n:p:t:o:"
    long_options = ["seed=", "range=", "samples=", "partition_portions=", "temperatures=", "output_file="]

    try:
        arguments, values = getopt.getopt(opt_arguments, options, long_options)

        for argument, value in arguments:

            if argument in ("-s", "--seed"):
                seed = parse_int_opt(value)
            elif argument in ("-r", "--range"):
                range_limits = [int(s) for s in value.split("-")]
            elif argument in ("-n", "--samples"):
                samples = parse_int(value, -1)
            elif argument in ("-p", "--partition_portions"):
                set_portions = parse_portions(value)
            elif argument in ("-t", "--temperatures"):
                temperatures = temperatures_from_description(value)
            elif argument in ("-o", "--output_file"):
                file_path_out = value.replace("\\","/")

        if len(range_limits) != 2:
            print("Grid size range is missing")

        elif samples <= 0:
            print("Number of samples must be positive")

        else:
            min_size = range_limits[0]
            max_size = range_limits[1]
            above_max_size = max_size + 1
            nmb_sizes = above_max_size - min_size

            if nmb_sizes < 0:
                print("Minimum grid size can not be greater than maximum")

            elif min_size < 3:
                print("Minimum grid must be at least 3")

            else:
                print(f"Running {nmb_sizes} grid sizes from {min_size}x{min_size} to {max_size}x{max_size} with {samples} samples for each size")
                if file_path_out == None:
                    print("Output file not given, only writing to console")
                else:
                    print(f"Output will be stored on {file_path_out}")

                if seed != None:
                    random.seed(seed)
                results = {}
                for size in range(min_size, above_max_size):
                    adj_mat = Graph.grid_graph(size, size)
                    nmb_exp_rank = 0
                    min_rank_known = True
                    sum_rank = 0
                    print(f"Starting running {samples} of grid size {size}x{size}")
                    start_time = time.time()

                    for _ in range(samples):
                        partition = random_partition(adj_mat, set_portions)
                        cut_rank_annealing_row_formula(partition, temperatures, False)
                        cut_rank = partition.cut_rank

                        if not is_even_bipartition(partition):
                            min_rank_known = False
                        elif cut_rank < size:
                            print(f"Got rank {cut_rank}, below expected minimum {size}")
                            raise Exception("Unexpected rank")
                        elif cut_rank == size:
                            nmb_exp_rank += 1
                        
                        sum_rank += cut_rank

                    time_total = time.time() - start_time
                    if min_rank_known:
                        print(f"Completed in {time_total} sec, {nmb_exp_rank}/{samples} got minimum rank, average rank was {(sum_rank / samples)}")
                    else:
                        print(f"Completed in {time_total} sec, average rank was {(sum_rank / samples)} (minimum rank only known for even bipartitions)")
                    results[size] = {"success" : nmb_exp_rank if min_rank_known else "-", "sumRanks" : sum_rank, "time" : time_total}

                if file_path_out != None:
                    with open(file_path_out, "w") as outfile:
                        outfile.write("Size\tSamples\tSuccess\tAvg rank\tSeconds\n")
                        for size in range(min_size, above_max_size):
                            outfile.write(str(size) + "\t" + str(samples) + "\t" + str(results[size]["success"]) + "\t" + str(results[size]["sumRanks"] / samples) + "\t" + str(results[size]["time"]) + "\n")
                        print(f"Results written to {file_path_out}")



    except getopt.error as err:
        print(str(err))

def is_even_bipartition(partition : GraphPartition) -> bool:
    """Whether the partition has two subsets covering all nodes, with sizes differing by at most 1.
    For these partitions of an NxN grid, the minimum cut-rank is known to be N."""
    return len(partition.subsets) == 2 \
        and abs(len(partition.subsets[0]) - len(partition.subsets[1])) <= 1 \
        and sum(len(s) for s in partition.subsets) == partition.graph.nmb_nodes


if __name__=="__main__":
    grid_annealing_success(sys.argv[1:])
