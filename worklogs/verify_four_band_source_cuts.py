"""Trace the two source strands reaching each three-band meridian scar."""

from itertools import permutations
from math import factorial


def successor(row):
    return dict(zip(row, row[1:]+row[:1]))


def walk(advance, start):
    result = [start]
    current = advance[start]
    while current != start:
        result.append(current)
        current = advance[current]
    return result


def native_faces(lam):
    n = len(lam)
    target = [lam[n-1-j] for j in range(n)]
    row = [(name, j, end) for j in range(n)
           for name, end in [('a', 0), ('b', 0), ('c', 0), ('a', 1)]]
    row.extend(d for j in range(n) for d in [('b', n-1-j, 1), ('c', target.index(j), 1)])
    rotation = successor(row)
    face = {dart: rotation[name, j, 1-end] for dart in row for name, j, end in [dart]}
    runs = [walk(face, ('a', 0, 0)), walk(face, ('b', 0, 0))]
    assert set(runs[0]).isdisjoint(runs[1]) and sum(map(len, runs)) == 6*n
    result = []
    for run in runs:
        first = next(i for i, d in enumerate(run) if d[0] == 'c')
        gaps = {}
        for name, j, end in run[first:]+run[:first]:
            if name == 'c':
                active = j
                gaps[active] = []
            else:
                gaps[active].append((name, j))
        result.append(gaps)
    return result


def verify(rho):
    k = len(rho)
    guard = (-1, -1)
    face_e = [guard]+[(i, d) for i in range(k) for d in range(4)]
    face_o = [guard]+[(i, d) for i in rho for d in (0, 3, 1, 2)]
    a, b = successor(face_e), successor(face_o)
    track = walk({z: a[b[z]] for z in a}, guard)
    assert track == [guard]+[(i, d) for i in rho for d in (1, 3, 2)]+[(i, 0) for i in range(k)]
    index = {z: i for i, z in enumerate(track)}
    b_num = {index[z]: index[b[z]] for z in track}
    lam = tuple(next(j for j in b_num if b_num[j] == i) for i in range(len(track)))
    n = len(lam)
    name = {n-1-j: z for z, j in index.items()}
    source, donor = native_faces(lam)
    for stream, expected in ((source, a), (donor, b)):
        dart_order = [name[j] for j in stream]
        assert successor(dart_order) == expected
    for j, gap in donor.items():
        assert gap == [('a', j), ('b', j)]
    heavy, = [j for j, gap in source.items() if any(role == 'a' for role, _ in gap)]
    assert a[name[heavy]] == guard
    assert [j for role, j in source[heavy] if role == 'a'] == list(range(n))
    pairs = {}
    for i in range(k):
        a0, a1, a3 = (i, 0), (i, 1), (i, 3)
        assert a[a0] == a1 and b[a0] == a3 and b[a3] == a1
        first, second = n-1-index[a0], n-1-index[a3]
        assert (first, second) == (k-1-i, 4*k-2-3*rho.index(i))
        pairs[first] = second
    recovered = tuple(k-1-first for first in sorted(pairs, key=pairs.get, reverse=True))
    assert recovered == tuple(rho)
    return tuple(sorted(pairs.items()))


def local_packet():
    # e_j=2j, o_j=2j+1. Close each window by its attaching interval.
    rotation = successor([0, 7]) | successor([1, 2, 5, 6, 3, 4])
    boundary = {dart: rotation[dart ^ 1] for dart in rotation}
    assert walk(boundary, 0) == [0, 2, 4, 6]
    assert walk(boundary, 1) == [1, 7, 3, 5]
    # The A-window attachment goes o_3 -> e_0, the B-window attachment
    # e_2 -> o_0. Their incoming bands occur on different boundary walks.
    assert boundary[6] == 0 and boundary[5] == 1


if __name__ == '__main__':
    local_packet()
    for k in range(1, 8):
        printed = {verify(rho) for rho in permutations(range(k))}
        assert len(printed) == factorial(k)
        print(f'{k} four-band packets, {len(printed)} distinct rooted one-edge pairings.')
