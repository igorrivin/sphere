"""Check edge degrees, free-face collapses and vertex links of the cone family."""

from collections import Counter, defaultdict
from itertools import combinations, pairwise
from random import Random

import networkx as nx


def zigzag(size):
    return [i // 2 + 1 if i % 2 == 0 else size - i // 2 for i in range(size)]


def edge(a, b):
    return tuple(sorted((a, b)))


def check(old_count, extra_paths):
    last_vertex = old_count + len(extra_paths)
    cones = [(i, zigzag(i - 1)) for i in range(3, old_count + 1)]
    cones.extend(enumerate(extra_paths, start=old_count + 1))
    edge_counts = Counter()
    links = {i: nx.Graph() for i in range(1, last_vertex + 1)}
    remaining_edges = {(1, 2)}
    remaining_triangles = set()
    for apex, path in cones:
        for a, b in pairwise(path):
            triangle = tuple(sorted((a, b, apex)))
            assert triangle not in remaining_triangles
            remaining_triangles.add(triangle)
            for x, y in combinations(triangle, 2):
                remaining_edges.add((x, y))
                edge_counts[(x, y)] += 1
                other = sum(triangle) - x - y
                links[other].add_edge(x, y)

    degree = max(edge_counts.values())
    assert degree <= (5 if extra_paths else 4)
    planar = {v for v, link in links.items() if nx.check_planarity(link)[0]}
    if not extra_paths:
        assert len(planar) == last_vertex
    else:
        assert all(v in planar for v in range(old_count + 1, last_vertex + 1))
        for v in range(1, old_count + 1):
            occupied = set()
            for apex, path in cones[old_count - 2 :]:
                adjacent = set(links[v][apex])
                assert 1 <= len(adjacent) <= 2 and not occupied & adjacent
                occupied.update(adjacent)

    triangle_incidence = defaultdict(set)
    for triangle in remaining_triangles:
        for side in combinations(triangle, 2):
            triangle_incidence[side].add(triangle)
    for apex, path in reversed(cones):
        for a, b in pairwise(path):
            free_side = edge(apex, a)
            triangle = tuple(sorted((apex, a, b)))
            assert triangle_incidence[free_side] == {triangle}
            remaining_edges.remove(free_side)
            remaining_triangles.remove(triangle)
            for side in combinations(triangle, 2):
                triangle_incidence[side].remove(triangle)
        assert [side for side in remaining_edges if apex in side] == [edge(apex, path[-1])]
        remaining_edges.remove(edge(apex, path[-1]))
    assert remaining_edges == {(1, 2)} and not remaining_triangles
    return degree, len(planar)


def main():
    for old_count in range(3, 51):
        check(old_count, [])
    print("All 1,272 base vertex links through 50 vertices are planar.")
    for size in (16, 24, 32, 48):
        labels = list(range(1, size + 1))
        Random(size).shuffle(labels)
        paths = [
            [labels[(v - 1 + shift) % size] for v in zigzag(size)]
            for shift in range(size // 8)
        ]
        degree, planar = check(size, paths)
        print(f"{size} old vertices, {len(paths)} extra cones, maximum degree {degree}, "
              f"{planar}/{size + len(paths)} planar links, complete collapse")


if __name__ == "__main__":
    main()
