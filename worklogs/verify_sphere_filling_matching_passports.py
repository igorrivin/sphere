"""Check the two matching families used in the sphere-filling equivalence."""

from itertools import permutations
from math import factorial, prod

from verify_two_singular_links_in_the_module_family import cycle_lengths, ring
from verify_sphere_permutations_on_mixed_circuits import check, shuffled_table


def successor(order):
    return dict(zip(order, order[1:] + order[:1]))


def orbit(mapping, start=0):
    sequence = [start]
    node = mapping[start]
    while node != start:
        sequence.append(node)
        node = mapping[node]
    return sequence


def pair_block_test(pi):
    k = len(pi)
    # Odd labels are the first bands of pairs, even positive labels the second.
    a = successor(list(range(2 * k + 1)))
    b = successor([0] + [label for i in pi for label in (2 * i - 1, 2 * i)])
    face = orbit({i: a[b[i]] for i in a})
    expected_face = [0] + [2 * i for i in pi] + list(range(1, 2 * k, 2))
    check(face == expected_face, "Incorrect face order")
    label_at = {name: i for i, name in enumerate(face)}
    sigma = [0] * len(face)
    for name, nxt in b.items():
        sigma[label_at[nxt]] = label_at[name]

    table, chosen = ring(len(face))
    table = shuffled_table(table, chosen, sigma)
    index = {v: i for i, v in enumerate(chosen)}
    # Read the two reverse-oriented vertex rotations from physical matchings.
    read_a = {i: index[table[table[v][0]][2]] for i, v in enumerate(chosen)}
    read_b = {i: index[table[table[v][1]][0]] for i, v in enumerate(chosen)}
    name = {v: i for i, v in enumerate(orbit(read_a))}
    decoded = [name[v] for v in orbit(read_b)]
    check(len(decoded) == len(face), "Vertex orbit is short")
    check(decoded[0] == 0 and decoded[1::2] == [2 * i - 1 for i in pi], "Wrong first bands")
    check(decoded[2::2] == [2 * i for i in pi], "Wrong second bands")


def pairings(matching, unused):
    if not unused:
        yield matching
        return
    first, *rest = unused
    for index, other in enumerate(rest):
        matching[first] = other
        matching[other] = first
        yield from pairings(matching, rest[:index] + rest[index + 1:])


def maximal_count(genus):
    p = 4 * genus
    matchings = pairings([0] * p, list(range(p)))
    actual = sum(
        len(cycle_lengths([(i + 1) % p for i in matching])) == 1
        for matching in matchings
    )
    expected = prod(range(1, p, 2)) // (2 * genus + 1)
    check(actual == expected, (genus, actual, expected))
    return actual


if __name__ == "__main__":
    counts = [maximal_count(g) for g in range(1, 4)]
    for k in range(1, 9):
        for pi in permutations(range(1, k + 1)):
            pair_block_test(pi)
    total = sum(factorial(k) for k in range(1, 9))
    print(f"{total} two-bank permutations recovered from physical rotations; maximal counts {counts}")
