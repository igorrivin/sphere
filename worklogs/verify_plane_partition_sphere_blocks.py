"""Exhaust the strip words and check their rotations, charts and integral leaf elimination."""

from collections import Counter
from itertools import product


BLOCKS = (
    ((0, 4), (1, 3), (2,)),
    ((0, 4, 3), (1,), (2,)),
    ((0, 3), (1, 2), (4,)),
    ((0, 2), (1,), (3, 4)),
)


def orbits(perm):
    unseen = set(range(len(perm)))
    out = []
    while unseen:
        j = min(unseen)
        orbit = []
        while j in unseen:
            unseen.remove(j)
            orbit.append(j)
            j = perm[j]
        out.append(tuple(orbit))
    return out


def partition(word):
    n = 4*len(word)+1
    parent = list(range(n))
    def find(j):
        while parent[j] != j:
            j = parent[j]
        return j
    charts = []
    for i, choice in enumerate(word):
        a = 2*i+1
        slots = ((1-a) % n, a, a+1, (-a-1) % n, -a % n)
        charts.append((slots, BLOCKS[choice]))
        for block in BLOCKS[choice]:
            for j in block[1:]:
                parent[find(slots[j])] = find(slots[block[0]])
    groups = {}
    for j in range(n):
        groups.setdefault(find(j), []).append(j)
    for slots, blocks in charts:
        for u in range(5):
            for v in range(5):
                assert (find(slots[u]) == find(slots[v])) == any(u in A and v in A for A in blocks)
    perm = list(range(n))
    for sites in groups.values():
        for j, u in enumerate(sites):
            perm[u] = sites[j-1]
    return tuple(perm)


def verify(word):
    r = partition(word)
    n = len(r)
    p = tuple(-v % n for v in r)
    tp = tuple((v+1) % n for v in p)
    rp = tuple((v+1) % n for v in r)
    assert len(orbits(p)) == len(orbits(tp)) == 1
    left, right = orbits(r), orbits(rp)
    assert len(left) == len(right) == (n+1)//2

    # On 2H alternating minus/plus slots, verify disjointness for each chart.
    for offset in (0, 1):
        pairs = []
        for z in range(n):
            a = 2*((-z) % n)
            b = 2*((z-offset) % n)+1
            aa, bb = sorted((a, b))
            assert all((aa < u < bb) == (aa < v < bb) for u, v in pairs)
            pairs.append((a, b))

    relators = [set(orbit) for orbit in left+right]
    edges = set(range(n))
    while edges:
        leaf = next(row for row in relators if len(row) == 1)
        killed, = leaf
        for row in relators:
            row.discard(killed)
        edges.remove(killed)
    if word[0] == 1:
        assert max(map(len, left)) >= 3 and max(map(len, right)) >= 3
    return p


if __name__ == "__main__":
    for m in range(1, 6):
        seen = Counter(verify(choices) for choices in product(range(4), repeat=m))
        assert len(seen) == 4**m and max(seen.values()) == 1
        print(f"H={4*m+1} verified {len(seen)} rooted sphere inputs", flush=True)
