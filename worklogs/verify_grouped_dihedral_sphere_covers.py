"""Check the full Artin movie and an anonymous graph reconstruction for grouped gates."""

from itertools import combinations
from random import Random

from verify_calibrated_dihedral_sphere_covers import (
    check,
    decode_groups,
    reflection_pairs,
    run_grouped_braid,
)


def check_graph(m, edges, phases, rng):
    groups = tuple(tuple(pair for pair in phase if pair in edges) for phase in phases)
    matrix, crossings = run_grouped_braid(m, groups)
    check(crossings == 50*m+28, "common braid length changed")
    for _ in range(2):
        recovered = decode_groups(matrix, m, rng)
        check(groups == recovered, "anonymous graph recovery failed")


def main():
    rng = Random(1729)
    for m in (5, 7, 11):
        phases = reflection_pairs(m)
        possible = tuple(combinations(range(m), 2))
        if m == 5:
            cases = ({pair for i, pair in enumerate(possible) if mask & (1 << i)}
                     for mask in range(1 << len(possible)))
        else:
            cases = [set(), set(possible), {edge for edge in possible if 0 in edge}]
            cases.extend({pair for phase in phases for pair in rng.sample(phase, n)}
                         for n in range((m+1)//2))
            cases.extend({e for e in possible if rng.randrange(3) == 0} for _ in range(30))
        count = 0
        for edges in cases:
            check_graph(m, edges, phases, rng)
            count += 1
        print(f"m={m}, {count} graphs, {50*m+28} braid crossings")


if __name__ == "__main__":
    main()
