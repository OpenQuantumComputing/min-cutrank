import sys
import getopt
import random
from min_cutrank.test_tools import graph_from_description, parse_int_opt, run_greedy_min_rank, parse_portions
from min_cutrank.partition_builder import random_partition
from min_cutrank.graph_partition import GraphPartition

def run_greedy(opt_arguments: list[str]) -> GraphPartition | None:
    """
    Test program for verifying the swap cut-rank formulas and for validating the variables in the GraphPartition object.

    The program starts with a random partition of a given size over a graph and runs a greedy algorithm that applies swaps as long as there are improvments possible.
    At each iteration, the cut ranks for all possible swaps are calculated by the different cut-rank calculation methods selected by the paramters,
    if two different methods give different rank for the same swap, an exception is raised.
    One of the cut-rank methods will also do a validitation test on all the variables in the GraphPartition object.

    Parameters:
    -s N        The random seed. If omited, no seed is set for the random function. Random numbers can be used to build the graph, and is used to select which swap to apply if several give the same rank improvement.
    -g Graph    The graph setup. See 'graph_from_description' for details
    -p P1,P2,.. The sizes of the partition sets as portions of the number of all nodes, see 'parse_portions'.
                If the portions sum to less than 1, a last set gets the rest, e.g. '0.1,0.6' gives a tripartition
                with portions 0.1, 0.6 and 0.3. Default is 0.5, i.e. an even bipartition.
    -m Methods  Lists the cut-rank methods to be tested, separated by comma. The alternatives are
                'gauss' calculates each swap cut-rank by Gauss-Jordan elimination on the adjacency matrix
                The swap cut-ranks are calculated for each pair of partition sets (A, B). The formula methods are
                'single' calculates them by #A x #B separate calls to 'single_swap_cut_rank_delta'
                'row' calculates them by #A separate calls to 'one_to_many_swap_cut_ranks'
                'all' calculates them by one single call to 'all_swap_cut_ranks'
                'apply' calculates the swap cut-ranks by actually applying the swaps to the GraphPartition object
                'validate' does the same as 'apply', but also validates all the variables of the GraphPartition object after the swap has been applied

    Returns the final partition, or None if the arguments were invalid.
    """

    seed = None
    graph_setup = None
    set_portions = [0.5, 0.5]
    rank_calculation_methods = []

    options = "s:g:p:m:"
    long_options = ["seed=", "graph=", "partition_portions=", "methods="]

    try:
        arguments, values = getopt.getopt(opt_arguments, options, long_options)

        for argument, value in arguments:

            if argument in ("-s", "--seed"):
                seed = parse_int_opt(value)
            elif argument in ("-g", "--graph"):
                graph_setup = value
            elif argument in ("-p", "--partition_portions"):
                set_portions = parse_portions(value)
            elif argument in ("-m", "--methods"):
                rank_calculation_methods = value.split(",")

        if graph_setup == None:
            print("Graph setup missing")

        else:
            if seed != None:
                random.seed(seed)
            graph_adj_matrix = graph_from_description(graph_setup)
            graph_partition = random_partition(graph_adj_matrix, set_portions)

            run_greedy_min_rank(graph_partition, rank_calculation_methods)
            return graph_partition

    except getopt.error as err:
        print(str(err))

    return None

if __name__=="__main__":
    run_greedy(sys.argv[1:])
