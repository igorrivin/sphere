"""Check ribbon faces, both surgery eliminations and the exact dipole count."""

from collections import Counter, defaultdict, deque
from itertools import combinations, permutations
from math import comb, factorial
from random import Random


def face_belts(rotations, twisted):
    """Each dart is a pair (edge index, shore bit); its corners are distinct."""
    corner_neighbor = {}
    for around in rotations:
        for dart, following in zip(around, around[1:] + around[:1]):
            corner_neighbor[dart, 1] = (following, 0)
            corner_neighbor[following, 0] = (dart, 1)

    corner_face = {}
    face_words = []
    for corner in corner_neighbor:
        if corner in corner_face:
            continue
        word = []
        current = corner
        while current not in corner_face:
            (edge, side), end = current
            other = ((edge, 1 - side), end if edge in twisted else 1 - end)
            assert other not in corner_face
            corner_face[current] = corner_face[other] = len(face_words)
            word.append((edge, 1 - 2 * side))
            current = corner_neighbor[other]
        assert current == corner
        face_words.append(word)

    edges = {dart[0] for dart, end in corner_neighbor}
    belts = {e: (corner_face[(e, 0), 0], corner_face[(e, 0), 1]) for e in edges}
    assert sum(map(len, face_words)) == 2 * len(edges)
    return face_words, belts


def reduced_rank(rotations, twisted, primal_tree):
    words, belts = face_belts(rotations, twisted)
    dual = defaultdict(list)
    for edge, (a, b) in belts.items():
        if edge not in primal_tree:
            dual[a].append((b, edge))
            dual[b].append((a, edge))

    pending = deque([0])
    parent_edges = {}
    topology = [0]
    while pending:
        a = pending.popleft()
        for b, edge in dual[a]:
            if b != 0 and b not in parent_edges:
                parent_edges[b] = edge
                topology.append(b)
                pending.append(b)
    assert len(topology) == len(words)
    rank = len(belts) - len(rotations) + 1
    residual = set(belts) - set(primal_tree) - set(parent_edges.values())
    assert len(residual) == rank - len(words) + 1

    killed_meridians = {0}
    for a in topology[1:]:
        live_punctures = [
            b for b in belts[parent_edges[a]] if b not in killed_meridians
        ]
        assert live_punctures == [a]
        killed_meridians.add(a)
    assert all(set(belts[e]) <= killed_meridians for e in residual)

    solvable = set(residual)
    for a in reversed(topology[1:]):
        new = [e for e, sign in words[a] if e not in primal_tree and e not in solvable]
        assert new == [parent_edges[a]]
        solvable.add(parent_edges[a])
    assert solvable == set(belts) - set(primal_tree)
    return len(residual)


def dipole(order):
    n = len(order) + 1
    return [[(e, 0) for e in range(n)], [(e, 1) for e in (0, *order)]]


def prefix_banks(order):
    """Expand both dipole vertices into rooted plane binary trees at all leaves."""
    j = len(order)
    rotations = []
    next_edge = j + 1
    tree = {0}

    def bank(indices, parent_dart, side):
        nonlocal next_edge
        if len(indices) == 1:
            rotations.append([parent_dart, (indices[0], side)])
            return
        first_edge, second_edge = next_edge, next_edge + 1
        next_edge += 2
        tree.update((first_edge, second_edge))
        rotations.append([parent_dart, (first_edge, 0), (second_edge, 0)])
        half = len(indices) // 2
        bank(indices[:half], (first_edge, 1), side)
        bank(indices[half:], (second_edge, 1), side)

    bank(tuple(range(1, j + 1)), (0, 0), 0)
    bank(order, (0, 1), 1)
    assert len(rotations) == 4 * j - 2
    return rotations, tree


def residual_orders(order):
    rotations = dipole(order)
    words, belts = face_belts(rotations, set())
    n = len(order) + 1
    k = n - len(words)
    found = set()
    for residual in combinations(range(1, n), k):
        retained = {0, *residual}
        dual = defaultdict(list)
        for e, (a, b) in belts.items():
            if e not in retained:
                dual[a].append(b)
                dual[b].append(a)
        reached = {0}
        pending = [0]
        while pending:
            a = pending.pop()
            new = set(dual[a]) - reached
            pending.extend(new)
            reached.update(new)
        if len(reached) == len(words):
            label = {e: i + 1 for i, e in enumerate(residual)}
            found.add(tuple(label[e] for e in order if e in label))
    return found


def compressed_order(order):
    target = (0, *order)
    n = len(target)
    successor = dict(zip(target, target[1:] + target[:1]))
    cuts = [e for e in range(n) if successor[e] != (e - 1) % n]
    if not cuts:
        return ()
    blocks = {}
    for i, first in enumerate(cuts):
        e = first
        while True:
            blocks[e] = i
            e = (e + 1) % n
            if e in cuts:
                break
    root_block = blocks[0]
    read = []
    for e in target:
        b = (blocks[e] - root_block) % len(cuts)
        if not read or read[-1] != b:
            read.append(b)
    if len(read) > 1 and read[-1] == read[0]:
        read.pop()
    assert sorted(read) == list(range(len(cuts)))
    return tuple(read[1:])


def quadrangulate(order):
    k = len(order)
    target = (0, *order)
    successor = dict(zip(target, target[1:] + target[:1]))
    entering = 0
    corners = []
    for turn in range(2 * (k + 1)):
        corners.append(entering)
        entering = successor[entering] if turn % 2 == 0 else (entering + 1) % (k + 1)
    assert entering == 0 and len(set(corners[::2])) == k + 1
    diagonals = list(range(k + 1, 2 * k))
    source_rotation = [0, *range(1, k + 1), *reversed(diagonals)]
    inserted = dict(zip(corners[3 : 2 * k : 2], diagonals))
    target_rotation = []
    for e in target:
        if e in inserted:
            target_rotation.append(inserted[e])
        target_rotation.append(e)
    words, _ = face_belts(
        [[(e, 0) for e in source_rotation], [(e, 1) for e in target_rotation]], set()
    )
    assert all(len(word) == 4 for word in words)
    rooted = target_rotation.index(0)
    target_rotation = target_rotation[rooted:] + target_rotation[:rooted]
    assert tuple(e for e in target_rotation[1:] if e <= k) == order
    renamed = {e: i for i, e in enumerate(source_rotation)}
    return tuple(renamed[e] for e in target_rotation[1:])


def inflate(order, n, cuts):
    cuts = sorted(cuts)
    blocks = []
    for i, start in enumerate(cuts):
        block = [start]
        while (block[-1] + 1) % n != cuts[(i + 1) % len(cuts)]:
            block.append((block[-1] + 1) % n)
        blocks.append(block)
    root = next(i for i, block in enumerate(blocks) if 0 in block)
    target = [
        e for i in (0, *order) for e in reversed(blocks[(i + root) % len(blocks)])
    ]
    origin = target.index(0)
    return tuple((target[origin:] + target[:origin])[1:])


def main():
    stirling = [1]
    dipoles = 0
    bank_checks = 0
    all_tree_checks = 0
    quadrangulations = 0
    rng = Random(20261212)
    for n in range(1, 11):
        stirling = [0] + [
            stirling[i - 1] + (n - 1) * (stirling[i] if i < n else 0)
            for i in range(1, n + 1)
        ]
        if n < 3:
            continue
        degree = n - 1
        counts = Counter()
        for order in permutations(range(1, degree)):
            k = reduced_rank(dipole(order), set(), {0})
            counts[k] += 1
            if 0 < k <= 6 and k == degree - 1:
                macro = quadrangulate(order)
                size = 4 * k
                full = inflate(macro, size, rng.sample(range(size), 2 * k))
                assert compressed_order(full) == macro
                words, _ = face_belts(dipole(full), set())
                assert Counter(map(len, words)) == {2: size - 2 * k, 4: k}
                quadrangulations += 1
            if degree <= 7 and k:
                compressed = compressed_order(order)
                assert k + 1 <= len(compressed) + 1 <= 2 * k
                choices = residual_orders(order)
                assert choices == residual_orders(compressed)
                assert all(reduced_rank(dipole(r), set(), {0}) == k for r in choices)
                all_tree_checks += 1
            if degree in (3, 5):
                rotations, tree = prefix_banks(order)
                assert reduced_rank(rotations, set(), tree) == k
                bank_checks += 1
        predicted = {
            k: stirling[degree - k] // comb(degree + 1, 2) for k in range(0, degree, 2)
        }
        assert counts == predicted
        assert sum(counts.values()) == factorial(degree - 1)
        dipoles += sum(counts.values())

    for j in (2, 4, 8, 16, 32):
        for _ in range(32):
            order = rng.sample(range(1, j + 1), j)
            rotations, tree = prefix_banks(order)
            assert reduced_rank(rotations, set(), tree) == reduced_rank(
                dipole(order), set(), {0}
            )
            twisted = {e for e in range(j + 1) if rng.randrange(2)}
            assert reduced_rank(rotations, twisted, tree) == reduced_rank(
                dipole(order), twisted, {0}
            )
            bank_checks += 2
    print(
        f"{dipoles} dipole matchings at 2–9 edges and {bank_checks} full bank charts passed"
    )

    print(
        f"All {quadrangulations} quadrangulated residuals retained the prescribed face counts"
    )
    print(
        f"All dual-tree choices agreed in {all_tree_checks} positive-rank strip reductions"
    )


if __name__ == "__main__":
    main()
