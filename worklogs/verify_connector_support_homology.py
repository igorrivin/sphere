"""Test fillings on the actual cell closure retained by the adjacent-connector construction."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import permutations
from math import factorial

from verify_short_caps_on_the_connector_cusp import build


def add_column(basis, vector):
    while vector:
        pivot = vector.bit_length() - 1
        if pivot not in basis:
            basis[pivot] = vector
            return True
        vector ^= basis[pivot]
    return False


def retained_cells(tri, lengths):
    """Only the last fan of each round is discarded. All its older tetrahedra persist."""
    offset = 24 * len(lengths)
    keep = set(range(offset))
    for length in lengths:
        keep.update(range(offset, offset + 64))
        offset += 64 + 2 * length
    assert offset == tri.size()
    faces = {tri.tetrahedron(i).triangle(j).index() for i in keep for j in range(4)}
    return keep, faces


def triangle_data(tri):
    edges, boundaries = {}, {}
    for face in tri.triangles():
        indices = [face.edge(j).index() for j in range(3)]
        edges[face.index()] = set(indices)
        boundaries[face.index()] = (1 << indices[0]) ^ (1 << indices[1]) ^ (1 << indices[2])
    return edges, boundaries


def chain_data(tri, faces, edges, boundaries):
    present = set().union(*(edges[f] for f in faces))
    vertices = {tri.edge(e).vertex(j).index() for e in present for j in (0, 1)}
    parents = {v: v for v in vertices}

    def root(v):
        while parents[v] != v:
            parents[v] = parents[parents[v]]
            v = parents[v]
        return v

    for e in present:
        a, b = (root(tri.edge(e).vertex(j).index()) for j in (0, 1))
        parents[b] = a
    assert len({root(v) for v in vertices}) == 1
    basis = {}
    for f in sorted(faces):
        add_column(basis, boundaries[f])
    return present, basis, len(present) - len(vertices) + 1 - len(basis)


def support_test(tri, lengths):
    keep, faces = retained_cells(tri, lengths)
    edges, boundaries = triangle_data(tri)
    present, basis, original = chain_data(tri, faces, edges, boundaries)
    vertices = {tri.edge(e).vertex(j).index() for e in present for j in (0, 1)}
    additions, groups = set(), defaultdict(list)
    for f in sorted(edges.keys() - faces):
        missing = edges[f] - present
        if not missing:
            if add_column(basis, boundaries[f]):
                additions.add(f)
        elif len(missing) == 1:
            e, = missing
            if (boundaries[f] >> e) & 1 and all(
                tri.edge(e).vertex(j).index() in vertices for j in (0, 1)
            ):
                groups[e].append(f)

    single_count = len(additions)
    for group in groups.values():
        representative = group[0]
        for f in group[1:]:
            if add_column(basis, boundaries[f] ^ boundaries[representative]):
                additions.update((representative, f))
    new_edges, _, residual = chain_data(tri, faces | additions, edges, boundaries)
    assert original - residual >= single_count
    assert len(additions) <= 2 * (original - residual)
    assert len(new_edges - present) <= original - residual
    return len(keep), original, original - single_count, residual, len(additions)


def check_matching(matching):
    tri, lengths = build(matching)
    return matching, tri.isoSig(), lengths, support_test(tri, lengths)


def report(results, expected=None):
    signatures, ranks, volumes = set(), Counter(), Counter()
    for matching, signature, lengths, (kept, initial, singles, final, added) in results:
        assert kept == 88 * len(matching)
        signatures.add(signature)
        ranks[initial, singles, final] += 1
        volumes[kept + 2 * sum(lengths)] += 1
        print(f"{matching}  cap lengths {lengths}  retained tetrahedra {kept}  "
              f"ranks {initial}, {singles}, {final}  added triangles {added}", flush=True)
    print(f"Distinct sphere signatures {len(signatures)}. Rank triples {dict(sorted(ranks.items()))}.")
    print(f"Chronological volumes {dict(sorted(volumes.items()))}.")
    if expected is not None:
        assert sum(ranks.values()) == expected
    return len(signatures), ranks


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, help="test every permutation of this order")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1 or (args.order is not None and args.order < 1):
        parser.error("order and worker count must be positive")
    if args.order is None:
        examples = [*permutations(range(3)), (1, 3, 0, 4, 2)]
        distinct, ranks = report(map(check_matching, examples))
        assert distinct == 7 and ranks == {(0, 0, 0): 6, (1, 1, 0): 1}
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            total = factorial(args.order)
            distinct, ranks = report(pool.map(check_matching, permutations(range(args.order))), total)
        if args.order <= 5:
            assert distinct == total
            expected = {(0, 0, 0): total} if args.order < 5 else {(0, 0, 0): 116, (1, 1, 0): 4}
            assert ranks == expected
