"""Verify the local covering permutations, ramification orbits, and braid linkings."""
from collections import Counter
from itertools import combinations, permutations


def check(condition, message):
    if not condition:
        raise ValueError(message)


def make_tree(q, triples):
    next_sheet = 1
    edges = [[] for _ in range(q + len(triples))]
    for i in range(q):
        edges[i].append((0, next_sheet))
        next_sheet += 1
    for b, triple in enumerate(triples, start=q):
        satellite = next_sheet
        next_sheet += 1
        edges[b].append((0, satellite))
        for i in triple:
            edges[i].append((satellite, next_sheet))
            next_sheet += 1
    return next_sheet, edges


def compose(generator_edges, permutation):
    result = list(permutation)
    for a, b in generator_edges:
        result[a], result[b] = result[b], result[a]
    return result


def cycles(permutation):
    remaining = set(range(len(permutation)))
    while remaining:
        block = []
        point = next(iter(remaining))
        while point in remaining:
            remaining.remove(point)
            block.append(point)
            point = permutation[point]
        yield block


def check_star(q, triples):
    d, edges = make_tree(q, triples)
    check(d == 1 + q + 4 * len(triples), "sheet degree")
    ramification = [list(range(len(support))) for support in edges]
    crossing_counts = Counter()
    for index, triple in enumerate(triples):
        connector = q + index
        satellite = edges[connector][0][1]
        expected = list(range(d))
        expected[0], expected[satellite] = satellite, 0
        for i in triple:
            root_leaf = edges[i][0][1]
            occurrence = next(n for n, edge in enumerate(edges[i]) if edge[0] == satellite)
            active_leaf = edges[i][occurrence][1]
            expected[root_leaf], expected[active_leaf] = active_leaf, root_leaf
            current = ramification[i]
            current[0], current[occurrence] = current[occurrence], current[0]

        for order in permutations((*triple, connector)):
            boundary = list(range(d))
            for i in order:
                boundary = compose(edges[i], boundary)
            lengths = sorted(map(len, cycles(boundary)))
            check(lengths[-1] == 8 and all(x <= 2 for x in lengths[:-1]),
                  "unexpected orbit boundary length")
            fourth = [boundary[boundary[boundary[boundary[i]]]] for i in range(d)]
            check(fourth == expected, "fourth boundary return is not the required deck exchange")

        for i in range(q):
            boundary = compose(edges[connector], compose(edges[i], list(range(d))))
            sixth = list(range(d))
            for _ in range(6):
                sixth = [boundary[x] for x in sixth]
            pair_flip = list(range(d))
            if i in triple:
                other_leaf = next(end for start, end in edges[i] if start == satellite)
                root_leaf = edges[i][0][1]
                pair_flip[0], pair_flip[satellite] = satellite, 0
                pair_flip[root_leaf], pair_flip[other_leaf] = other_leaf, root_leaf
            check(sixth == pair_flip, "common-base pair gate has wrong lift")
            # Use adjacent half-twists for the local two- or three-point disk.
            if i in triple:
                row, half_turns = [i, connector, i], 3
            else:
                row, half_turns = [i, connector], 4
            crossings = 0
            for _ in range(half_turns):
                for width in range(len(row) - 1, 0, -1):
                    for j in range(width):
                        crossings += row[j] != row[j+1]
                        row[j], row[j+1] = row[j+1], row[j]
            check(crossings == 2 * (2 + int(i in triple)), "common-base linking")

        # Adjacent positive crossings of the seven-point half-rotation.
        points = [*triple, connector, *reversed(triple)]
        for width in range(6, 0, -1):
            for j in range(width):
                a, b = points[j:j+2]
                if a != b:
                    crossing_counts[tuple(sorted((a, b)))] += 1
                points[j], points[j+1] = b, a
        check(points == [*triple, connector, *reversed(triple)], "endpoint colours changed")

    check(all(len(list(cycles(action))) == 1 for action in ramification), "split ramification fibre")
    for a, b in combinations(range(q + len(triples)), 2):
        if a >= q:
            expected_lk = 0
        elif b >= q:
            expected_lk = int(a in triples[b - q])
        else:
            expected_lk = 2 * sum({a, b}.issubset(triple) for triple in triples)
        check(crossing_counts[a, b] == 2 * expected_lk, "native linking matrix")
    if all(len(es) == 4 for es in edges[:q]):
        identified = {x for pair, c in crossing_counts.items() if c == 4 for x in pair}
        check(identified == set(range(q)), "anonymous dictionary detection")
        recovered = {tuple(i for i in range(q) if crossing_counts[i, j] == 2)
                     for j in range(q, q + len(triples))}
        check(recovered == {tuple(sorted(triple)) for triple in triples}, "row recovery")


if __name__ == "__main__":
    fano = [tuple(sorted(((a + off) % 7 for off in (0, 1, 3)))) for a in range(7)]
    count = 0
    gates = 0
    for size in range(1, 8):
        for subset in combinations(fano, size):
            check_star(7, subset)
            count += 1
            gates += size
    triples = [(x, 3 + (x + b) % 3, 6 + (x + 2*b) % 3)
               for b in range(3) for x in range(3)]
    check_star(9, triples)
    print(f"Verified {count+1} hypergraphs, {24*(gates+len(triples))} ordered local returns, "
          f"{7*gates+9*len(triples)} common-base pair gates and both regular decoders.")
