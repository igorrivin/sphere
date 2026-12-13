"""Check the exact mixture and all orders of three six-vertex test components."""

from fractions import Fraction as F
from itertools import permutations
from math import factorial


def require(condition):
    if not condition:
        raise AssertionError("directed polygon check failed")


def arithmetic():
    harmonic, cut_two, cut_three = (F(w, 4771) for w in (3120, 886, 765))
    ratio = F(44520, 4771)
    require(harmonic + cut_two + cut_three == 1)
    require(ratio / (3 * (1 + ratio)) == F(14840, 49291))
    deviations = []
    greedy = {}
    for d in range(3, 10):
        f = F(1, d)
        if d <= 5:
            f += F(1, 2 * (d - 1) * d * (d + 1))
        a = 1 - harmonic * f - cut_two / 2 * (d == 3) - cut_three / 3 * (d <= 4)
        greedy[d] = F(7, 60) - F(1, (d + 1) * (d + 2))
        deviations.append(ratio * greedy[d] - a)
    require(deviations == [0, 0, 0, F(148, 4771), F(5258, 100191),
                           F(955, 14313), F(12043, 157443)])
    require(ratio * greedy[9] - 1 == F(201, 52481))
    require(ratio * sum(m * greedy[d] for d, m in [(3, 98), (4, 49), (5, 8)]) == 106)
    require(98 * F(17, 48) + 49 * F(31, 120) + 8 * F(49, 240) == 49)
    require(F(155, 4) < 49)


def all_orders(outgoing):
    vertices = tuple(range(len(outgoing)))
    witnesses = {}
    for v in vertices:
        forbidden = {v, *outgoing[v]}
        witnesses[v] = next((w, z) for w in outgoing[v] for z in outgoing[w]
                            if z not in forbidden)
    counts = [0] * len(vertices)
    for order in permutations(vertices):
        rank = {v: i for i, v in enumerate(order)}
        first = {v for v in order if all(rank[v] < rank[w] for w in outgoing[v])}
        colours = {}
        for v in order:
            w, z = witnesses[v]
            others = outgoing[v] - {w}
            if rank[z] < rank[w] < rank[v] and all(rank[v] < rank[x] for x in others):
                require(w not in first)
                counts[v] += 1
                colours[v] = 1 - colours[w] if w in colours else 0
        shores = [{v for v in colours if colours[v] == side} for side in (0, 1)]
        kept = first | max(shores, key=len)
        require(2 * (len(kept) - len(first)) >= len(colours))
        require(all(rank[v] < rank[w] for v in kept for w in outgoing[v] & kept))
    total = factorial(len(vertices))
    for v in vertices:
        d = len(outgoing[v])
        require(counts[v] * d * (d + 1) * (d + 2) == total)
    return total


if __name__ == "__main__":
    arithmetic()
    count = 0
    for extras in [({2},) * 6, ({2, 3, 4},) * 6,
                   (set(), {2}, {2, 3}, {2, 3, 4}, {4}, set())]:
        outgoing = [{(v + step) % 6 for step in ({1} | extra)}
                    for v, extra in enumerate(extras)]
        count += all_orders(outgoing)
    print(f"Exact mixture verified; {count} vertex orders checked.")
