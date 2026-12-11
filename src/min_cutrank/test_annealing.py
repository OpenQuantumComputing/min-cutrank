import numpy as np
import sys
import time
import getopt
import random
from min_cutrank.cut_rank_annealing import cut_rank_annealing_direct, cut_rank_annealing_row_formula
from min_cutrank.test_tools import parse_bool, graph_from_description, parse_int_opt, temperatures_from_description, parse_portions
from min_cutrank.partition_builder import random_partition
from min_cutrank.graph_partition import GraphPartition


def test_annealing_method(annealing_method, name : str, partition : GraphPartition, temperatures, log : bool) -> GraphPartition:
    print(f"Testing annealing method '{name}'")
    partition_copy = partition.clone()
    start = time.time()
    annealing_method(partition_copy, temperatures, log)
    end = time.time()
    print(f"Annealing method '{name}' completed at cut-rank {partition_copy.cut_rank} in {end - start} sec")
    return partition_copy


def run_annealing(opt_arguments: list[str]) -> dict[str, GraphPartition]:
    """
    Test program for the annealing algorithm.

    The program starts with a random partition of a given size over a graph and runs each of the specified annealing algorithm implementations on the graph.
    The same graph partition, temperatures and randomness initialization is used on all algorithms, so they are all expected to give the same intermediate and finel outcomes.
    TO-DO: Compare ranks after each row selection for the different algorithms, raise Exception at deviations.

    Parameters:
    -s N        The random seed. If omited, no seed is set for the random function. Random numbers can be used to build the graph, and are used to select which swaps to apply during the annealing algorithm.
    -g Graph    The graph setup. See 'graph_from_description' for details
    -p P1,P2,.. The sizes of the partition sets as portions of the number of all nodes, see 'parse_portions'.
                If the portions sum to less than 1, a last set gets the rest, e.g. '0.1,0.6' gives a tripartition
                with portions 0.1, 0.6 and 0.3. Default is 0.5, i.e. an even bipartition.
    -t Temp     The temperature setup. See 'temperatures_from_description'. Default is '1e0.1s10', i.e. 10 temperatures on a linear range from 1.0 to 0.1
    -m Methods  Lists the annealing algorithms to be used, separated by comma. The alternatives are
                'gauss' calculates each swap cut-rank by Gauss-Jordan elimination on the adjacency matrix
                'formula' calculates the swap cut-ranks for each selected element in the first partition set by one single call to 'row_swap_cut_ranks'
    -l Bool     Whether the rank at the beginning and after each temperature sweep should be logged to the console.

    Returns the final partition for each annealing method that was run, keyed by the method name.
    """

    seed = None
    graph_setup = None
    set_portions = [0.5, 0.5]

    cut_rank_methods = []
    temperatures = np.linspace(1.0, 0.1, 10)
    log = True

    options = "s:g:p:t:m:l:"
    long_options = ["seed=", "graph=", "partition_portions=", "temperatures=", "cut_rank_methods=", "log="]

    final_partitions = {}

    try:
        arguments, values = getopt.getopt(opt_arguments, options, long_options)

        for argument, value in arguments:

            if argument in ("-s", "--seed"):
                seed = parse_int_opt(value)
            elif argument in ("-g", "--graph"):
                graph_setup = value
            elif argument in ("-p", "--partition_portions"):
                set_portions = parse_portions(value)
            elif argument in ("-t", "--temperatures"):
                temperatures = temperatures_from_description(value)
            elif argument in ("-m", "--cut_rank_methods"):
                cut_rank_methods = value.split(",")
            elif argument in ("-l", "--log"):
                log = parse_bool(value, False)

        if graph_setup == None:
            print("Graph setup missing, see documentation.")

        else:
            if seed != None:
                random.seed(seed)
            graph_adj_matrix = graph_from_description(graph_setup)
            graph_partition = random_partition(graph_adj_matrix, set_portions)

            seed_algo = random.randint(0, 65535)
            if cut_rank_methods == []:
                print("No cut-rank annealing methods specified, see documentation.")
            else:
                for cut_rank_m in cut_rank_methods:
                    random.seed(seed_algo)
                    
                    if cut_rank_m == "gauss":
                        final_partitions[cut_rank_m] = test_annealing_method(cut_rank_annealing_direct, "Gauss-Jordan elimination cut-rank calculation", graph_partition, temperatures, log)

                    elif cut_rank_m == "formula":
                        final_partitions[cut_rank_m] = test_annealing_method(cut_rank_annealing_row_formula, "Formula for all cut-ranks on row", graph_partition, temperatures, log)

                    else:
                        print(f"Unknown cut-rank annealing method: '{cut_rank_m}'")

    except getopt.error as err:
        print(str(err))

    return final_partitions

if __name__=="__main__":
    run_annealing(sys.argv[1:])
