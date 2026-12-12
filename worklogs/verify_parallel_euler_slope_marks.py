"""Explicit regular-fibre fillings, their relative subtree sums and chronological marks."""

from collections import defaultdict
from functools import cmp_to_key
from itertools import combinations, pairwise, product
from random import Random

from regina import engine as R


def closed_product(coefficients):
    # Positive hole order follows the orientation of its deleted disk.
    cuff_slopes = [0, *coefficients]
    count = len(cuff_slopes)
    width = max(3, count)
    faces = []
    holes = []
    for j in range(width):
        q = (j + 1) % width
        face = (0, 2 + j, 2 + q)
        faces.append((1, 2 + q, 2 + j))
        if j >= count:
            faces.append(face)
            continue
        rim = tuple(width + 2 + 3 * j + p for p in range(3))
        holes.append(rim)
        for p in range(3):
            a, b = face[p], face[(p + 1) % 3]
            c, d = rim[p], rim[(p + 1) % 3]
            faces.extend(((a, b, d), (a, d, c)))
    opposite = {}
    for rim, sign in zip(holes, cuff_slopes):
        for p in range(3):
            a, b = rim[p], rim[(p + 1) % 3]
            opposite[a, b] = 1 if sign < 0 else -1
            opposite[b, a] = -opposite[a, b]

    def compare(x, y):
        return opposite.get((x, y), x - y)

    cells = []
    for face in faces:
        ordered = sorted(face, key=cmp_to_key(compare))
        for level in range(3):
            lower = [(level, x) for x in ordered]
            upper = [((level + 1) % 3, x) for x in ordered]
            for cut in range(3):
                cells.append(tuple(lower[: cut + 1] + upper[cut:]))
    facets = defaultdict(list)
    for i, tet in enumerate(cells):
        for face in combinations(tet, 3):
            facets[frozenset(face)].append(i)
    open_faces = [f for f, mates in facets.items() if len(mates) == 1]
    for hole, (rim, sign) in enumerate(zip(holes, cuff_slopes)):
        panels = defaultdict(list)
        for face in open_faces:
            if all(x in rim for level, x in face):
                labels = {(level - sign * rim.index(x)) % 3 for level, x in face}
                band = next(i for i in labels if (i + 1) % 3 in labels)
                assert labels == {band, (band + 1) % 3}
                panels[band].append(tuple(sorted(face)))
        for band in range(3):
            assert len(panels[band]) == 6
            for height in (band, (band + 1) % 3):
                centre = (3, 3 * hole + height)
                points = [((height + sign * j) % 3, x) for j, x in enumerate(rim)]
                for j in range(3):
                    panels[band].append((centre, points[j], points[(j + 1) % 3]))
            tip = (4, 3 * hole + band)
            cells.extend((tip, *face) for face in panels[band])
    facets.clear()
    for i, tet in enumerate(cells):
        for side in range(4):
            facets[frozenset(tet[:side] + tet[side + 1 :])].append((i, side))
    tri = R.Triangulation3()
    tets = [tri.newTetrahedron() for _ in cells]
    for pair in facets.values():
        assert len(pair) == 2
        (i, side), (j, other) = pair
        gluing = [
            other if p == side else cells[j].index(v) for p, v in enumerate(cells[i])
        ]
        tets[i].join(side, tets[j], R.Perm4(*gluing))
    assert tri.isValid() and tri.isClosed() and tri.isOrientable()
    size = tri.size()
    tri.simplify()
    target = abs(sum(coefficients))
    h = tri.homology()
    assert h.rank() == (target == 0)
    assert h.countInvariantFactors() == (target > 1)
    if target > 1:
        assert h.invariantFactor(0).stringValue() == str(target)
    assert tri.isSphere() == (target == 1)
    return size


def select_turns(word, menu, rng):
    edges = list(pairwise(word))
    by_type = defaultdict(list)
    for i, kind in enumerate(edges):
        by_type[kind].append(i)
    chosen = {
        i
        for i in range(len(edges) - 1)
        if tuple(word[i : i + 3]) in menu and rng.randrange(3)
    }
    left = defaultdict(list)
    right = defaultdict(list)
    for packet in by_type.values():
        for rank, i in enumerate(packet):
            if i in chosen:
                left[tuple(word[i : i + 3])].append((edges[i], rank))
            if i - 1 in chosen:
                right[tuple(word[i - 1 : i + 2])].append((edges[i], rank))
    found = {
        (by_type[p][a], by_type[q][b])
        for t in left
        for (p, a), (q, b) in zip(left[t], right[t], strict=True)
    }
    assert found == {(i, i + 1) for i in chosen}


def word_transcript(word, h):
    width = 4
    mask = (width >> h) - 1
    packets = defaultdict(list)
    for i, kind in enumerate(pairwise(word)):
        packets[kind].append(i)
    ledger = {kind: len(items) for kind, items in packets.items()}
    bits = {
        (kind, r): word[i + 2] >> (2 - h)
        for kind, items in packets.items()
        for r, i in enumerate(items[:-1])
    }
    tails = []
    exceptional = []
    used = defaultdict(int)
    for i, letter in enumerate(word[2:]):
        kind = word[i : i + 2]
        pos = used[kind]
        used[kind] += 1
        tails.append(letter & mask)
        if pos + 1 == ledger[kind]:
            exceptional.append(letter >> (2 - h))
    guesses = iter(exceptional)
    result = list(word[:2])
    used.clear()
    for tail in tails:
        kind = tuple(result[-2:])
        pos = used[kind]
        used[kind] += 1
        high = next(guesses) if pos + 1 == ledger[kind] else bits[kind, pos]
        result.append((high << (2 - h)) | tail)
    assert result == list(word) and len(exceptional) <= len(ledger)
    assert next(guesses, None) is None


def main():
    tested = []
    for size in range(1, 5):
        for signs in product((-1, 1), repeat=size):
            tested.append(closed_product(signs))
    for suffix in product(range(4), repeat=6):
        for h in (1, 2):
            word_transcript((0, 1, *suffix), h)
    rng = Random(20261212)
    for width in range(2, 10):
        for _ in range(10):
            menu = set()
            for v in range(width):
                for _chart in range(2):
                    for a, b in enumerate(rng.sample(range(width), width)):
                        menu.add((a, v, b))
            select_turns(rng.choices(range(width), k=450), menu, rng)
    print(
        f"{len(tested)} closed regular-fibre fillings passed ({min(tested)}–{max(tested)} tetrahedra); 80 partial Euler records and 8,192 true-next-letter transcripts decoded"
    )


if __name__ == "__main__":
    main()
