"""Check directly prescribed guard cycles and both square elimination orders."""

from collections import Counter, defaultdict
from itertools import product
from random import Random


def orbits(permutation):
    unseen = set(range(len(permutation)))
    result = []
    while unseen:
        start = min(unseen)
        current = start
        orbit = []
        while current in unseen:
            unseen.remove(current)
            orbit.append(current)
            current = permutation[current]
        assert current == start
        result.append(tuple(orbit))
    return result


def guard_cycles(blocks):
    m = sum(map(len, blocks))
    rho = [None] * m
    for block in blocks:
        for source, target in zip(block, block[1:] + block[:1]):
            rho[source] = target
    mate = [None] * (2 * m)
    for i, target in enumerate(rho):
        source_guard = (2 * i - 1) % (2 * m)
        mate[source_guard] = 2 * target
        mate[2 * target] = source_guard
    faces = orbits([(x + 1) % (2 * m) for x in mate])
    variable_rows = [tuple(s // 2 for s in face) for face in faces if face[0] % 2 == 0]
    guard_rows = [tuple(s // 2 for s in face) for face in faces if face[0] % 2 == 1]
    assert {frozenset(row) for row in variable_rows} == {frozenset(b) for b in blocks}
    for face in variable_rows:
        assert all(rho[v] == face[i-1] for i, v in enumerate(face))
    expected = orbits([rho[(i + 1) % m] for i in range(m)])
    assert set(guard_rows) == set(expected)
    return len(guard_rows)


def prufer_tree(words, count):
    degrees = [1] * count
    for v in words:
        degrees[v] += 1
    edges = []
    for v in words:
        leaf = degrees.index(1)
        edges.append((leaf, v))
        degrees[leaf] = 0
        degrees[v] -= 1
    last = [v for v, d in enumerate(degrees) if d == 1]
    edges.append(tuple(last))
    return tuple(edges)


def check_squares(trees, g, bank_edges=None):
    if bank_edges is None:
        bank_edges = [(bank, bank + 1) for bank in range(len(trees))]
    incidence = defaultdict(dict)
    for idx, (a, b) in enumerate(bank_edges):
        incidence[a][b] = idx
        incidence[b][a] = idx
    # A rooted traversal determines opposite legal orders of bank elimination.
    rooted = []
    queue = [0]
    seen = {0}
    for a in queue:
        for b, idx in incidence[a].items():
            if b not in seen:
                rooted.append((a, b, idx))
                seen.add(b)
                queue.append(b)

    real_passages = Counter()
    tested = set()
    visits = defaultdict(set)
    words = {}
    for a, b, idx in rooted:
        for u, v in trees[idx]:
            track = (idx, u, v)
            word = [((a,u), 1), ((b,u), -1), ((b,v), 1), ((a,v), -1)]
            words[track] = word
            for socket, _ in word:
                visits[socket].add(track)
                real_passages[socket] += 1
    assert sum(real_passages.values()) == 4 * g * len(trees)
    for _, b, idx in reversed(rooted):
        row = {(idx,u,v) for u, v in trees[idx]}
        while row:
            for u in range(g+1):
                live = visits[b,u] - tested
                if len(live) == 1:
                    track = next(iter(live))
                    assert track in row
                    tested.add(track)
                    row.remove(track)
                    break
            else:
                raise AssertionError("no geometric meridian pivot")
    killed = {(0,u) for u in range(g+1)} | {(b,0) for b in seen}
    for _, _, idx in rooted:
        left = {track for track in tested if track[0] == idx}
        while left:
            for track in sorted(left):
                active = [letter for letter,_ in words[track] if letter not in killed]
                if len(active) <= 1:
                    killed.update(active)
                    left.remove(track)
                    break
            else:
                raise AssertionError("no longitudinal pivot")
    assert len(killed) == (len(trees)+1)*(g+1)


def main():
    rng = Random(2130187)
    different = set()
    for _ in range(1500):
        m = rng.randrange(2, 80)
        sites = rng.sample(range(m), m)
        cuts = [0] + [i for i in range(1,m) if rng.randrange(6) == 0] + [m]
        blocks = [sites[a:b] for a,b in zip(cuts, cuts[1:])]
        different.add(guard_cycles(blocks))
    assert max(different) > 1
    count = 0
    for g, gaps in [(1,4),(2,3),(3,2),(4,1)]:
        trees = [prufer_tree(word,g+1) for word in product(range(g+1), repeat=g-1)]
        assert len(trees) == (g+1)**(g-1)
        for chosen in product(trees, repeat=gaps):
            check_squares(chosen, g)
            count += 1
    for _ in range(100):
        g = rng.randrange(2,31)
        gaps = rng.randrange(1,16)
        trees = [prufer_tree(rng.choices(range(g+1), k=g-1),g+1) for _ in range(gaps)]
        bank_edges = prufer_tree(rng.choices(range(gaps+1), k=gaps-1), gaps+1)
        check_squares(trees, g, bank_edges)
    print(f"1500 arbitrary guard orders with {len(different)} observed guard face counts; "
          f"{count} exhaustive square fillings and 100 larger arbitrary bank-tree eliminations")


if __name__ == '__main__':
    main()
