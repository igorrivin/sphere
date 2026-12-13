"""Enumerate retained native excursions and check compatible orientable rotations."""

import argparse
from itertools import combinations
from pathlib import Path

from syncplan_link_rotations import solve
from verify_pairing_loops_on_the_gu_rim import build_registered_sphere
from verify_three_edge_permutation_register import head_register


def census(permutation, executable):
    n = len(permutation)
    native = build_registered_sphere(permutation, range(n), False)
    lengths = native[-1]
    visits = [(i, j) for i, length in enumerate(lengths) for j in range((length - 3) // 4)]
    positive = [0] * (len(visits) + 1)
    for size in range(len(visits) + 1):
        for subset in combinations(visits, size):
            rows = [set() for _ in permutation]
            for i, j in subset:
                rows[i].add(j)
            mesh = head_register(permutation, excursion_rows=rows, native=native)
            if solve(mesh, executable)["compatible"]:
                positive[size] += 1
    assert positive[-1] == 1
    return lengths, positive


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('permutation', nargs='+', type=int)
    parser.add_argument('--solver', type=Path, required=True)
    args = parser.parse_args()
    lengths, positive = census(args.permutation, args.solver)
    print(f'Native cap lengths {lengths}')
    print(f'Compatible subsets by number of retained excursions {positive}')
