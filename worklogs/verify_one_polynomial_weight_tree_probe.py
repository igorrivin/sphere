#!/usr/bin/env python3
"""Check the finite path actions, mixed-radix link readout and unlabelled fibres."""
from collections import Counter
from itertools import permutations, product
from math import factorial


def apply_word(d, edges):
    image = list(range(d))
    for u, v in edges:
        image = [v if x == u else u if x == v else x for x in image]
    return tuple(image)


def is_full_cycle(image):
    seen = set()
    x = 0
    while x not in seen:
        seen.add(x)
        x = image[x]
    return len(seen) == len(image)


def check_path(m):
    s, t = (m + 1) // 2, m // 2
    radix = s + 1
    odd = [(i-1, i) for i in range(1, m+1, 2)]
    even = [(i-1, i) for i in range(2, m+1, 2)]
    full = apply_word(m+1, odd + even)
    if not is_full_cycle(full):
        raise ValueError("The observer is disconnected")
    records = Counter()
    for po in permutations(range(s)):
        for pe in permutations(range(t)):
            if apply_word(m+1, [odd[i] for i in po] + [even[i] for i in pe]) != full:
                raise ValueError("A phase changed the full monodromy")
            coords = [[0, 0] for _ in range(m+1)]
            for j, e in enumerate(po):
                for v in odd[e]:
                    coords[v][0] = j+1
            for j, e in enumerate(pe):
                for v in even[e]:
                    coords[v][1] = j+1
            totals = []
            for i, j in coords:
                degree = int(i > 0) + int(j > 0)
                value = degree + 2*(i + radix*j)
                recovered_degree = 1 if value % 2 else 2
                j_out, i_out = divmod((value-recovered_degree)//2, radix)
                if (i_out, j_out) != (i, j):
                    raise ValueError("The vertex readout failed")
                totals.append(value)
            records[tuple(sorted(totals))] += 1
    if max(records.values()) > 2 or sum(records.values()) != factorial(s)*factorial(t):
        raise ValueError("Unexpected path reversal multiplicity")
    return len(records)


def check_blocks(w, h):
    radix = w + 2
    choices = list(product(permutations(range(1, w+1)), permutations(range(1, w))))
    records = set()
    for blocks in product(choices, repeat=h):
        word = []
        for b, (even, odd) in enumerate(blocks):
            for offset, e in enumerate(even):
                word.append((0, b*w+e))
                if offset < w-1:
                    word.append((odd[offset], 0))
            if b < h-1:
                word.append((w + b % 2, 0))
        coords = [(0, 0), *word, (0, 0)]
        observations = []
        ends = [[] for _ in blocks]
        for left, right in zip(coords, coords[1:]):
            old_i, old_j = left[0]+right[0], left[1]+right[1]
            measured = (1 if old_i == 0 else 2) + 2*(old_i+radix*old_j)
            degree = 1 if measured % 2 else 2
            j, i = divmod((measured-degree)//2, radix)
            ends[(j-1)//w].append((i, j))
            observations.append(measured)
        for b, vertices in enumerate(ends):
            start = 0 if b == 0 else w + (b-1) % 2
            stop = 0 if b == h-1 else w + b % 2
            possible = []
            for v in vertices:
                if v[0] != start:
                    continue
                walk = [v]
                for step in range(2*w-1):
                    col = 1 if step % 2 == 0 else 0
                    candidates = [a for a in vertices if a != walk[-1] and a[col] == walk[-1][col]]
                    if len(candidates) != 1:
                        raise ValueError("Block does not recover an internal edge")
                    walk.append(candidates[0])
                if walk[-1][0] != stop:
                    raise ValueError("Missing block delimiter")
                possible.append((tuple(node[1]-b*w for node in walk[:-1:2]),
                                 tuple(node[0] for node in walk[1:-1:2])))
            if blocks[b] not in possible:
                raise ValueError("Block reconstruction missed input ordering")
        records.add(tuple(sorted(observations)))
    raw = len(choices)**h
    expected = raw if h >= 2 else raw//2
    if len(records) != expected:
        raise ValueError("Unexpected count after forgetting block order")
    return len(records)


if __name__ == "__main__":
    for m in range(2, 11):
        print(f"{m} edges, {check_path(m)} scalar multisets")
    for width, blocks in ((2, 1), (2, 3), (3, 2), (4, 1)):
        print(f"width {width}, {blocks} blocks, {check_blocks(width, blocks)} scalar multisets")
