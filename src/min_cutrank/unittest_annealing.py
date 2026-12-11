import unittest
import io
import os
import re
from contextlib import redirect_stdout
from min_cutrank.graph_partition import GraphPartition
from min_cutrank.compare_grid_annealing import compare_grid_annealing
from min_cutrank.grid_annealing_success import grid_annealing_success
from min_cutrank.sparse_annealing import run_sparse_annealing
from min_cutrank.test_annealing import run_annealing
from min_cutrank.test_cut_rank import run_greedy


class TestAnnealing(unittest.TestCase):
    """Tests for running the top level programs. Each test checks that the program runs without errors,
    and that its console output (with timings masked), and its final partition where there is one,
    match the reference files in 'reference_output'. The programs are run with fixed random seeds, so
    any change in the results means that the algorithms behave differently.

    If a change in behavior is intended, regenerate the reference files by running the tests with the
    environment variable UPDATE_REFERENCE_OUTPUT=1, and review the changes to the files before committing them."""

    maxDiff = None

    # Tests with bipartitions

    def test_run_greedy_validate(self):
        self.check_output_and_result(run_greedy, "-s 12345 -g r20 -p 0.5 -m validate")

    def test_run_sparse_annealing(self):
        self.check_output(run_sparse_annealing, "-s 12345 -r 10-15 -c 2.0 -n 5 -p 0.5")

    def test_run_annealing(self):
        self.check_output_and_results(run_annealing, "-s 12345 -g g5x6 -m gauss,formula", ["gauss", "formula"])

    def test_run_compare_grid_annealing(self):
        self.check_output(compare_grid_annealing, "-s 12345 -r 5-6")

    def test_run_grid_annealing_success(self):
        self.check_output(grid_annealing_success, "-s 12345 -r 5-6 -n 2")


    # Tests with 3-partitions

    def test_run_greedy_validate_3part(self):
        self.check_output_and_result(run_greedy, "-s 12345 -g r20 -p 0.3,0.3 -m validate")

    def test_run_sparse_annealing_3part(self):
        self.check_output(run_sparse_annealing, "-s 12345 -r 10-15 -c 2.0 -n 5 -p 0.3,0.3")

    def test_run_annealing_3part(self):
        self.check_output_and_results(run_annealing, "-s 12345 -g g5x6 -m gauss,formula -p 0.3,0.3", ["gauss", "formula"])

    def test_run_compare_grid_annealing_3part(self):
        self.check_output(compare_grid_annealing, "-s 12345 -r 5-6 -p 0.3,0.3")

    def test_run_grid_annealing_success_3part(self):
        self.check_output(grid_annealing_success, "-s 12345 -r 5-6 -n 2 -p 0.3,0.3")


    # Tests with 4-partitions

    def test_run_greedy_validate_4part(self):
        self.check_output_and_result(run_greedy, "-s 12345 -g r20 -p 0.25,0.25,0.25 -m validate")

    def test_run_sparse_annealing_4part(self):
        self.check_output(run_sparse_annealing, "-s 12345 -r 10-15 -c 2.0 -n 5 -p 0.25,0.25,0.25")

    def test_run_annealing_4part(self):
        self.check_output_and_results(run_annealing, "-s 12345 -g g5x6 -m gauss,formula -p 0.25,0.25,0.25", ["gauss", "formula"])

    def test_run_compare_grid_annealing_4part(self):
        self.check_output(compare_grid_annealing, "-s 12345 -r 5-6 -p 0.25,0.25,0.25")

    def test_run_grid_annealing_success_4part(self):
        self.check_output(grid_annealing_success, "-s 12345 -r 5-6 -n 2 -p 0.25,0.25,0.25")


    # Supporting methods

    def check_output(self, program, arguments: str):
        """Runs the program and compares its output with the reference. Returns the program's return value."""
        output, result = run_captured(program, arguments)
        self.assertMatchesReference("output", output)
        return result

    def check_output_and_result(self, program, arguments: str) -> None:
        """Runs a program that returns a single final partition, and compares its output and the partition with the references."""
        partition = self.check_output(program, arguments)
        if partition is None:
            self.fail("The program returned no partition")
        self.assertMatchesReference("partition", describe_partition(partition))

    def check_output_and_results(self, program, arguments: str, methods: list[str]) -> None:
        """Runs a program that returns a final partition for each of the given methods, keyed by method name,
        and compares its output and the partitions with the references."""
        partitions = self.check_output(program, arguments)
        self.assertEqual(methods, list(partitions.keys()))
        self.assertMatchesReference("partition", "".join(f"Method '{method}':\n{describe_partition(p)}" for method, p in partitions.items()))


    def assertMatchesReference(self, kind: str, actual: str) -> None:
        """Compares the actual text with the reference file for this test and the given kind of result."""

        test_name = self._testMethodName.removeprefix("test_")
        path = os.path.join(REFERENCE_DIR, f"{test_name}.{kind}.txt")

        if os.environ.get(UPDATE_REFERENCE_ENV) == "1":
            os.makedirs(REFERENCE_DIR, exist_ok=True)
            with open(path, "w", encoding="utf-8", newline="\n") as file:
                file.write(actual)
            return

        if not os.path.exists(path):
            self.fail(f"Reference file '{path}' is missing. Run the tests with {UPDATE_REFERENCE_ENV}=1 to create it.")

        with open(path, encoding="utf-8") as file:
            expected = file.read()
        self.assertEqual(expected, actual, f"The {kind} differs from the reference file '{path}'")


REFERENCE_DIR = os.path.join(os.path.dirname(__file__), "reference_output")
"""Directory with the expected output and final partitions of the tests, one file of each per test."""

UPDATE_REFERENCE_ENV = "UPDATE_REFERENCE_OUTPUT"
"""Set this environment variable to 1 to write the reference files from the current results instead of comparing against them."""

_TIMING = re.compile(r"\d+(\.\d+)?([eE][-+]?\d+)? sec\b")


def split(arguments: str) -> list[str]:
    return arguments.split()


def run_captured(program, arguments: str):
    """Runs the program with the arguments, and returns its console output, with timings masked, and its return value."""
    output = io.StringIO()
    with redirect_stdout(output):
        result = program(split(arguments))
    return _TIMING.sub("<time> sec", output.getvalue()), result


def describe_partition(partition: GraphPartition) -> str:
    lines = [f"Cut-rank = {partition.cut_rank}"]
    lines += [f"Set {i + 1} = {subset}" for i, subset in enumerate(partition.subsets)]
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    unittest.main()
