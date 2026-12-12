"""Check the colouring inverse and one-row collision estimates on permutation arrays."""

from collections import Counter
from itertools import combinations, permutations, product
from math import exp, factorial
from random import Random


def column_partitions(rows):
    columns = []
    for word in zip(*rows):
        names = {}
        columns.append(tuple(names.setdefault(letter, len(names)) for letter in word))
    return tuple(columns)


def colour_count(partitions, header):
    d = len(partitions)
    vertices = {(a, label) for a, part in enumerate(partitions) for label in part}
    neighbours = {v: set() for v in vertices}
    cliques = [[(a, label) for label in set(part)] for a, part in enumerate(partitions)]
    cliques.extend([[(a, label) for a, label in enumerate(row)]
                    for row in zip(*partitions)])
    for clique in cliques:
        for v, w in combinations(clique, 2):
            neighbours[v].add(w)
            neighbours[w].add(v)
    colours = {(a, part[0]): a for a, part in enumerate(partitions)} if header else {}

    def complete():
        if len(colours) == len(vertices):
            return 1
        left = vertices - colours.keys()
        candidates = {v: set(range(d)) - {colours[w] for w in neighbours[v] if w in colours}
                      for v in left}
        v = min(left, key=lambda w: (len(candidates[w]), -len(neighbours[w]), w))
        total = 0
        for colour in candidates[v]:
            colours[v] = colour
            total += complete()
        colours.pop(v, None)
        return total

    return complete()


def check_fibres(d, length, header):
    perms = tuple(permutations(range(d)))
    prepend = (tuple(range(d)),) if header else ()
    counts = Counter(column_partitions(prepend + rows)
                     for rows in product(perms, repeat=length))
    assert sum(counts.values()) == factorial(d) ** length
    for parts, multiplicity in counts.items():
        assert colour_count(parts, header) == multiplicity
    return len(counts)


def check_collisions(actions, perms):
    d = len(actions)
    hamming = lambda a, b: sum(x != y for x, y in zip(a, b))
    distance = min(sum(hamming(f, b) for f in actions) for b in perms)
    disagreements = sum(hamming(a, b) for a, b in combinations(actions, 2))
    sum_x = 0
    sum_z = 0
    compatible = 0
    exponential_sum = 0.0
    for row in perms:
        loads = Counter(f[v] for f, v in zip(actions, row))
        pairs = sum(k * (k - 1) // 2 for k in loads.values())
        sum_x += pairs
        disjoint = sum(k // 2 for k in loads.values())
        sum_z += disjoint
        exponential_sum += exp(-disjoint / 8)
        compatible += int(pairs == 0)
    assert sum_x * d * (d - 1) == len(perms) * disagreements
    assert 9 * sum_z >= 2 * sum_x
    assert exponential_sum / len(perms) <= exp(-sum_z / (1024 * len(perms))) + 1e-12
    assert 2 * disagreements >= d * distance
    assert compatible / len(perms) <= exp(-distance / (288 * (d - 1))) + 1e-12


def main():
    fibre_count = sum(check_fibres(d, r, header)
                      for d, r in [(2, 5), (3, 4), (4, 2)]
                      for header in (False, True))
    action_count = 0
    rng = Random(27127)
    for d in (2, 3, 4, 5, 6):
        perms = tuple(permutations(range(d)))
        identity = perms[0]
        if d <= 4:
            records = ((identity, *tail) for tail in product(perms, repeat=d - 1))
        else:
            records = ((identity, *(rng.choice(perms) for _ in range(d - 1)))
                       for _ in range(30))
        for record in records:
            check_collisions(record, perms)
            action_count += 1
    print(f"{fibre_count} distinct column-partition fibres and "
          f"{action_count} normalized relabelling tests")


if __name__ == "__main__":
    main()
