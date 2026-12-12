"""Check trisection incidence tables and their guard matching realizations."""

from collections import Counter
from itertools import combinations, permutations, product
from math import factorial
from random import Random

from verify_short_cycle_knot_returns import cycles
from verify_square_root_transversal_returns import matchings


def turn(order, triple):
    a, b, c = triple
    replacements = {a: b, b: c, c: a}
    return tuple(replacements.get(z, z) for z in order)


def read_events(size, moves):
    occurrences = [[] for _ in range(size)]
    for time, triple in enumerate(moves):
        for site in triple:
            occurrences[site].append((site, time))
    packet_shift = {}
    event_move = {}
    for site, events in enumerate(occurrences):
        sentinel = (site, -1)
        packet = [sentinel, *events]
        for index, state in enumerate(packet):
            packet_shift[state] = packet[(index + 1) % len(packet)]
        event_move[sentinel] = sentinel
    for time, triple in enumerate(moves):
        for index, site in enumerate(triple):
            event_move[site, time] = (triple[(index + 1) % 3], time)
    result = []
    for site in range(size):
        point = (site, -1)
        while True:
            point = packet_shift[event_move[point]]
            if point[1] == -1:
                result.append(point[0])
                break
    return tuple(result), occurrences


def check_repairs(eta, rng):
    size = len(eta)
    numerical = tuple(range(1, size)) + (0,)
    old_faces = cycles([numerical[z] for z in eta])
    delta = numerical
    genus = (1 + size // 2 - len(old_faces)) // 2
    moves = []
    for _ in range(genus):
        order, = cycles(delta)
        rank = {z: i for i, z in enumerate(order)}
        face_next = [delta[z] for z in eta]
        eligible = []
        for face in cycles(face_next):
            first = min(face, key=rank.get)
            for h in face:
                if rank[first] < rank[face_next[h]] < rank[h]:
                    eligible.append((first, face_next[h], h))
        tri = rng.choice(eligible)
        delta = turn(delta, tri)
        moves.append(tri)
    computed, occurrences = read_events(size, moves)
    assert tuple(computed[z] for z in numerical) == delta
    for face in old_faces:
        times = [time for z in face for _, time in occurrences[z]]
        for a, b in combinations(set(times), 2):
            relevant = [t for t in times if t == a or t == b]
            changes = sum(t != relevant[i - 1] for i, t in enumerate(relevant))
            assert changes == 2
    return sum(len(packet) > 1 for packet in occurrences)


def triple_partitions(points):
    if not points:
        yield ()
        return
    first, *rest = points
    for a, b in combinations(rest, 2):
        others = [z for z in rest if z != a and z != b]
        for tail in triple_partitions(others):
            yield ((first, a, b), *tail)


def guard_matching(partition):
    count = 3 * len(partition)
    size = 2 * count
    numerical = tuple(range(1, size)) + (0,)
    delta = numerical
    moves = []
    for group in partition:
        order, = cycles(delta)
        triple = [z for z in order if z in {2 * v for v in group}]
        delta = turn(delta, triple)
        moves.append(triple)
    order, = cycles(delta)
    eta = [None] * size
    for i, value in enumerate(order):
        if value % 2 == 0:
            guard = order[i - 1]
            assert guard % 2 == 1
            eta[value], eta[guard] = guard, value
    decoded = [eta[(2 * i - 1) % size] // 2 for i in range(count)]
    assert {frozenset(row) for row in cycles(decoded)} == {frozenset(row) for row in partition}
    sigma = [numerical[z] for z in eta]
    assert sorted(len(row) for row in cycles(sigma)) == [3] * len(partition) + [count]
    test_delta = numerical
    for tri in moves:
        old_count = len(cycles([test_delta[z] for z in eta]))
        test_delta = turn(test_delta, tri)
        assert len(cycles([test_delta[z] for z in eta])) == old_count + 2
    return tuple(eta)


def check_three_bank_integrals():
    tested = 0
    for width in range(1, 6):
        bank = tuple(range(width))
        for b_order in permutations(bank):
            for c_order in permutations(bank):
                triples = [(i, width + j, 2 * width + k)
                           for i, (j, k) in enumerate(zip(b_order, c_order))]
                eta = guard_matching(triples)
                size = len(eta)
                delta = tuple(range(1, size)) + (0,)
                rows = cycles([delta[z] for z in eta])
                weights = [None] * size
                for i in bank:
                    weights[2 * i] = i + 1
                    weights[2 * (width + i)] = (width + 1) * (i + 1)
                decoded = set()
                for row in rows:
                    if row[0] % 2 == 1:
                        continue
                    pivot, = [site for site in row if site >= 4 * width]
                    weights[pivot] = -sum(weights[z] for z in row if z != pivot)
                    b, a = divmod(-weights[pivot], width + 1)
                    decoded.add((a - 1, width + b - 1, pivot // 2))
                assert decoded == set(triples)
                for v in range(0, size, 2):
                    weights[eta[v]] = -weights[v]
                assert all(sum(weights[z] for z in row) == 0 for row in rows)
                # The interface normalization uses differences around each triangle.
                socket = [i + 1 for i in bank] + [(width + 1) * (j + 1) for j in bank] + [0] * width
                differences = [0] * size
                for v in range(0, size, 2):
                    paired_socket = ((eta[v] + 1) % size) // 2
                    differences[v] = socket[v // 2] - socket[paired_socket]
                    differences[eta[v]] = -differences[v]
                assert all(sum(differences[z] for z in row) == 0 for row in rows)
                tested += 1
    return tested


def check_sparse_observer_readings():
    checked = 0
    for width in range(1, 5):
        bank = range(width)
        modes = tuple(product(range(3), repeat=width))
        inventory = Counter()
        for a_order in permutations(bank):
            for b_order in permutations(bank):
                triples = [(a, width + b, 2 * width + k)
                           for k, (a, b) in enumerate(zip(a_order, b_order))]
                eta = guard_matching(triples)
                exits = []
                for a, b, c in triples:
                    variable = 2 * c
                    guard = (variable - 1) % len(eta)
                    variable_exit = ((eta[variable] + 1) % len(eta)) // 2
                    guard_exit = eta[guard] // 2
                    assert {variable_exit, guard_exit} == {a, b}
                    exits.append((None, variable_exit, guard_exit))
                for choice in modes:
                    reading = tuple(exits[k][mode] for k, mode in enumerate(choice))
                    inventory[reading] += 1
                    checked += 1
        for reading, multiplicity in inventory.items():
            observed = [s for s in reading if s is not None]
            from_a = sum(s < width for s in observed)
            from_b = len(observed) - from_a
            assert multiplicity == factorial(width - from_a) * factorial(width - from_b)
    return checked


def main():
    rng = Random(20261212)
    checks = overlaps = 0
    for size in range(2, 13, 2):
        for pairs in matchings(list(range(size))):
            eta = [0] * size
            for a, b in pairs:
                eta[a], eta[b] = b, a
            overlaps += int(check_repairs(eta, rng) > 0)
            checks += 1
    table_count = 0
    for groups in range(1, 5):
        size = 3 * groups
        records = {guard_matching(p) for p in triple_partitions(list(range(size)))}
        assert len(records) == factorial(size) // (6 ** groups * factorial(groups))
        table_count += len(records)
    print(f"{checks} numerical repairs, including {overlaps} with reused sites; "
          f"{table_count} distinct guard matchings with exact ternary inverse; "
          f"{check_three_bank_integrals()} three-bank integral recoveries; "
          f"{check_sparse_observer_readings()} sparse one-partner readings")


if __name__ == "__main__":
    main()
