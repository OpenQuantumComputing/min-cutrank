import unittest
import sys
import random
from min_cutrank.compare_grid_annealing import compare_grid_annealing
from min_cutrank.grid_annealing_success import grid_annealing_success
from min_cutrank.sparse_annealing import run_sparse_annealing
from min_cutrank.test_annealing import run_annealing
from min_cutrank.test_cut_rank import run_greedy


def split(arguments: str) -> list[str]:
    return arguments.split(" ")


class TestAnnealing(unittest.TestCase):
    """Tests for runnning the top level programs. They do not verify any actual results,
    just that the code runs without errors."""

    # Tests with bipartitions

    def test_run_greedy_validate(self):

        run_greedy(split("-s 12345 -g r20 -p 0.5 -m validate"))


    def test_run_sparse_annealing(self):

        run_sparse_annealing(split("-s 12345 -r 10-15 -c 2.0 -n 5 -p 0.5"))


    def test_run_annealing(self):

        run_annealing(split("-s 12345 -g g5x6 -m gauss,formula"))


    def test_run_compare_grid_annealing(self):

        compare_grid_annealing(split("-s 12345 -r 5-6"))


    def test_run_grid_annealing_success(self):

        grid_annealing_success(split("-s 12345 -r 5-6 -n 2 "))

    # Tests with 3-partitions

    def test_run_greedy_validate_3part(self):

        run_greedy(split("-s 12345 -g r20 -p 0.3,0.3 -m validate"))


    def test_run_sparse_annealing_3part(self):

        run_sparse_annealing(split("-s 12345 -r 10-15 -c 2.0 -n 5 -p 0.3,0.3"))


    def test_run_annealing_3part(self):

        run_annealing(split("-s 12345 -g g5x6 -m gauss,formula -p 0.3,0.3"))


    def test_run_compare_grid_annealing_3part(self):

        compare_grid_annealing(split("-s 12345 -r 5-6 -p 0.3,0.3"))


    def test_run_grid_annealing_success_3part(self):

        grid_annealing_success(split("-s 12345 -r 5-6 -n 2 -p 0.3,0.3"))



if __name__ == "__main__":
    unittest.main()
