"""Check the ribbon test and all material pivot supports for alternating square roots."""

from itertools import permutations, product
from math import gcd
from random import Random

from verify_short_cycle_knot_returns import cycles, residual


def matchings(points):
    if not points:
        yield ()
        return
    first, *rest = points
    for i, other in enumerate(rest):
        for tail in matchings(rest[:i] + rest[i + 1:]):
            yield ((first, other),) + tail


def rank(matrix):
    rows = [row[:] for row in matrix]
    pivots = 0
    for column in range(len(rows[0])):
        source = next((i for i in range(pivots, len(rows)) if rows[i][column]), None)
        if source is None:
            continue
        rows[pivots], rows[source] = rows[source], rows[pivots]
        pivot_row = rows[pivots]
        for i in range(pivots + 1, len(rows)):
            x = rows[i][column]
            if x:
                common = gcd(x, pivot_row[column])
                rows[i] = [(pivot_row[column] // common) * a - (x // common) * b
                           for a, b in zip(rows[i], pivot_row)]
        pivots += 1
    return pivots


def root(pairs, phases, b):
    result = [None] * (2 * b * len(pairs))
    for (left, right), shift in zip(pairs, phases):
        for t in range(b):
            result[b * left + t] = b * right + (t + shift) % b
            result[b * right + t] = b * left + (t + 1 - shift) % b
    return result


def crossing_free(pairs, delta):
    order = cycles(delta)
    block = {x: k for k, word in enumerate(order) for x in word}
    if any(block[a] != block[b] for a, b in pairs):
        return False
    for word in order:
        chords = [tuple(sorted((word.index(a), word.index(b)))) for a, b in pairs if a in word]
        if any(a < u < b < v or u < a < v < b for a, b in chords for u, v in chords):
            return False
    return True


def components(adjacency):
    unseen = set(range(len(adjacency)))
    trees = []
    while unseen:
        start = unseen.pop()
        order = [start]
        parent_edge = {}
        for x in order:
            for y, dart in adjacency[x]:
                if y in unseen:
                    unseen.remove(y)
                    order.append(y)
                    parent_edge[y] = dart
        trees.append((order, parent_edge))
    return trees


def check(pairs, delta, b, rng):
    c = len(delta)
    eta = [0] * c
    signs = {}
    for k, (left, right) in enumerate(pairs):
        eta[left], eta[right] = right, left
        signs[left], signs[right] = (k, 1), (k, -1)
    faces = cycles(residual(eta, delta))
    face = {x: k for k, row in enumerate(faces) for x in row}
    adjacency = [[] for _ in faces]
    for a, z in pairs:
        adjacency[face[a]].append((face[z], z))
        adjacency[face[z]].append((face[a], a))
    trees = components(adjacency)
    rotations = len(cycles(delta))
    twice_genus = 2 * len(trees) - rotations + c // 2 - len(faces)
    deficiency = c // 2 - len(faces) + len(trees)
    assert twice_genus >= 0 and twice_genus % 2 == 0
    assert deficiency == rotations - len(trees) + twice_genus
    assert (deficiency == 0) == crossing_free(pairs, delta)

    representatives = [b * i + rng.randrange(b) for i in range(c)]
    selected = set(representatives)
    extra = list(range(c * b))
    for i, j in enumerate(delta):
        extra[representatives[i]] = representatives[j]
    transform = root(pairs, [rng.randrange(b) for _ in pairs], b)
    assert all(transform[transform[x]] == b * (x // b) + (x + 1) % b for x in range(b * c))
    for i, x in enumerate(representatives):
        segment = [x]
        while transform[segment[-1]] not in selected:
            segment.append(transform[segment[-1]])
        assert transform[segment[-1]] == representatives[eta[i]]
        assert len(segment) % 2 and sum(signs[v // b][1] for v in segment) == signs[i][1]
    matrix = []
    for row in cycles(residual(transform, extra)):
        observed = [0] * len(pairs)
        for v in row:
            k, sign = signs[v // b]
            observed[k] += sign
        matrix.append(observed)
        block_visits = {v // b for v in row if v in selected}
        assert any(block_visits == set(f) for f in faces)
    assert len(pairs) - rank(matrix) == deficiency
    if deficiency:
        return False

    # Orient each edge from its child-region dart. Build the full root on the
    # original numerical phases, including a scattered choice of transversal.
    oriented = []
    steps = []
    for order, parent_edge in trees:
        for region in reversed(order[1:]):
            child = parent_edge[region]
            oriented.append((child, eta[child]))
            steps.append((region, child))
    shifts = [(representatives[right] - representatives[left]) % b for left, right in oriented]
    transform = root(oriented, shifts, b)
    check_pivots(transform, representatives, extra, oriented, steps, face, b)
    return True


def check_pivots(transform, representatives, extra, oriented, steps, face, b):
    c = len(representatives)
    eta = {a: z for pair in oriented for a, z in (pair, pair[::-1])}
    selected = set(representatives)
    layers = []
    for selected_shore in ({a for a, _ in oriented}, {z for _, z in oriented}):
        ret = [b * (x // b) + (x + 1) % b if x // b in selected_shore else x
               for x in range(b * c)]
        layers.extend(cycles(residual(transform, ret)))
    assert all(len(edge) == 2 for edge in layers)
    face_rows = {face[next(x // b for x in row if x in selected)]: set(row)
                 for row in cycles(residual(transform, extra))}
    done = set()
    for region, child in steps:
        assert face_rows[region] - done == {representatives[child]}
        done.add(representatives[child])
        pair_sites = {x for x in range(b * c) if x // b in (child, eta[child])}
        while pair_sites - done:
            new = next((set(edge) - done for edge in layers
                        if set(edge) <= pair_sites and len(set(edge) - done) == 1), None)
            assert new
            done.update(new)
    assert len(done) == b * c


def planar_order(eta):
    c = len(eta)
    original = tuple((i + 1) % c for i in range(c))
    delta = original
    genus = (1 + c // 2 - len(cycles(residual(eta, original)))) // 2
    for _ in range(genus):
        (order,) = cycles(delta)
        position = {x: i for i, x in enumerate(order)}
        sigma = [delta[z] for z in eta]
        rows = cycles(sigma)
        minimum = {z: min(row, key=position.__getitem__) for row in rows for z in row}
        h = next(z for z in order if position[minimum[z]] < position[sigma[z]] < position[z])
        x, y = minimum[h], sigma[h]
        turn = {x: y, y: h, h: x}
        delta = tuple(turn.get(z, z) for z in delta)
        assert len(cycles(delta)) == 1
        assert len(cycles([delta[z] for z in eta])) == len(rows) + 2
    correction = [0] * c
    for x, y in zip(original, delta):
        correction[x] = y
    assert c - len(cycles(correction)) == 2 * genus
    assert sum(x != y for x, y in enumerate(correction)) <= 3 * genus
    assert all(len(row) % 2 for row in cycles(correction))
    return delta, genus


def check_packet_order(rng):
    b = 3
    roots = planar = scattered = 0
    for c in (2, 4, 6):
        # Scattered numerical names; the least representatives stay in block order.
        names = []
        for i in range(c):
            positions = list(range(b))
            rng.shuffle(positions)
            names.extend(c * j + i for j in positions)
        theta = [b * (x // b) + (x + 1) % b for x in range(b * c)]
        packets = []
        for block in cycles(theta):
            start = min(range(b), key=lambda j: names[block[j]])
            packets.append(block[start:] + block[:start])
        packets.sort(key=lambda block: names[block[0]])
        for pairs in matchings(list(range(c))):
            eta = [0] * c
            for x, y in pairs:
                eta[x], eta[y] = y, x
            delta, genus = planar_order(eta)
            assert crossing_free(pairs, delta)
            faces = cycles(residual(eta, delta))
            face = {i: j for j, row in enumerate(faces) for i in row}
            adjacency = [[] for _ in faces]
            for x, y in pairs:
                adjacency[face[x]].append((face[y], y))
                adjacency[face[y]].append((face[x], x))
            (order, parents), = components(adjacency)
            steps = [(region, parents[region]) for region in reversed(order[1:])]
            oriented = [(child, eta[child]) for child in parents.values()]
            assert len(oriented) == c // 2
            for phases in product(range(b), repeat=len(pairs)):
                transform = root(pairs, phases, b)
                representatives = [None] * c
                for child, parent in oriented:
                    start = packets[child][rng.randrange(b)]
                    representatives[child], representatives[parent] = start, transform[start]
                selected = set(representatives)
                listed_sites = [x for block in packets for x in block if x in selected]
                assert listed_sites == representatives
                scattered += listed_sites != sorted(listed_sites, key=names.__getitem__)
                extra = list(range(c * b))
                for j, x in enumerate(listed_sites):
                    extra[x] = listed_sites[delta[j]]
                check_pivots(transform, representatives, extra, oriented, steps, face, b)
                roots += 1
                planar += genus == 0
    return roots, planar, scattered


def main():
    rng = Random(202612125)
    tests = successes = 0
    for c in (2, 4, 6):
        for delta in permutations(range(c)):
            for pairs in matchings(list(range(c))):
                successes += check(pairs, delta, rng.choice((1, 2, 3, 5)), rng)
                tests += 1
    print(f"{tests} signed segment, rank and Euler checks; {successes} full triangular certificates")
    roots, planar, scattered = check_packet_order(rng)
    print(f"{roots} phased packet-order sphere certificates ({planar} planar, {scattered} changed site orders)")
    more = 0
    for c in (8, 10):
        for pairs in matchings(list(range(c))):
            eta = [0] * c
            for x, y in pairs:
                eta[x], eta[y] = y, x
            delta, _ = planar_order(eta)
            assert crossing_free(pairs, delta)
            more += 1
    print(f"{more} further minimal sparse corrections through ten blocks")


if __name__ == "__main__":
    main()
