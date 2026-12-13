"""Enumerate small coloured sheet trees by Prüfer words and canonical forms."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import comb, prod


def prufer_edges(word, size):
    if size == 1:
        return []
    degree = [1] * size
    for vertex in word:
        degree[vertex] += 1
    edges = []
    for vertex in word:
        leaf = degree.index(1)
        edges.append((leaf, vertex))
        degree[leaf] -= 1
        degree[vertex] -= 1
    edges.append(tuple(i for i, value in enumerate(degree) if value))
    return edges


def enumerate_types(size, colours):
    rooted = defaultdict(set)
    unrooted = defaultdict(set)
    for word in product(range(size), repeat=max(0, size - 2)):
        edges = prufer_edges(word, size)
        adjacency = [{} for _ in range(size)]
        profile = [0] * colours

        def key(vertex, parent):
            return tuple(
                (colour, key(other, vertex))
                for colour, other in sorted(adjacency[vertex].items())
                if other != parent
            )

        def assign(index):
            if index == len(edges):
                data = tuple(profile)
                # Every sheet labelling is enumerated, so sheet zero suffices here.
                rooted[data].add(key(0, None))
                unrooted[data].add(min(key(v, None) for v in range(size)))
                return
            u, v = edges[index]
            for colour in range(colours):
                if colour in adjacency[u] or colour in adjacency[v]:
                    continue
                adjacency[u][colour] = v
                adjacency[v][colour] = u
                profile[colour] += 1
                assign(index + 1)
                profile[colour] -= 1
                del adjacency[u][colour], adjacency[v][colour]

        assign(0)
    return rooted, unrooted


def formula(size, profile):
    return prod(
        Fraction(size, size - r) * comb(size - r, r) for r in profile
    ) / size


def check():
    cases = 0
    based_total = unbased_total = 0
    for colours, max_size in [(1, 6), (2, 7), (3, 6), (4, 5)]:
        inventories = {}
        for size in range(1, max_size + 1):
            rooted, unrooted = enumerate_types(size, colours)
            inventories[size] = rooted
            if size == 1:
                continue
            for profile in product(range(size), repeat=colours):
                if sum(profile) != size - 1:
                    continue
                expected = formula(size, profile)
                assert expected == len(rooted[profile]), (size, profile)
                odd = [i for i, value in enumerate(profile) if value % 2]
                symmetric = 0
                if size % 2 == 0 and len(odd) == 1:
                    half = tuple(value // 2 for value in profile)
                    for half_tree in inventories[size // 2][half]:
                        if all(colour != odd[0] for colour, _ in half_tree):
                            symmetric += 1
                assert expected / size + Fraction(symmetric, 2) == len(
                    unrooted[profile]
                ), (size, profile)
                based_total += len(rooted[profile])
                unbased_total += len(unrooted[profile])
                cases += 1
    print(f"{cases} profiles, {based_total} rooted and {unbased_total} unrooted types checked")


if __name__ == "__main__":
    check()
