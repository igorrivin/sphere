"""Enumerate the compatible rotations of thin permutation registers, one input at a time."""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import permutations, repeat
from pathlib import Path

from syncplan_link_rotations import solve
from verify_three_edge_permutation_register import head_register


def check(permutation, solver, output):
    name = "-".join(map(str, permutation))
    mesh = head_register(permutation)
    if output:
        (output / f"{name}.mesh.json").write_text(json.dumps(mesh) + "\n")
    result = solve(mesh, solver)
    if output:
        (output / f"{name}.witness.json").write_text(json.dumps(result) + "\n")
    return permutation, result["compatible"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sizes", nargs="+", type=int)
    parser.add_argument("--output", type=Path, help="save each mesh and verified decision")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--solver", type=Path, required=True)
    args = parser.parse_args()
    if min(args.sizes) < 1 or args.jobs < 1:
        parser.error("sizes and job count must be positive")
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for n in args.sizes:
            accepted, total = [], 0
            for word, valid in pool.map(check, permutations(range(n)), repeat(args.solver), repeat(args.output), chunksize=1):
                total += 1
                if valid:
                    accepted.append(word)
            print(f"n={n}: {len(accepted)} of {total} accepted", flush=True)
            for word in accepted:
                print(" ".join(map(str, word)), flush=True)
