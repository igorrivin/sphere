"""Check unlabeled Euler fibres, noncrossing local splices, and adjacency observations."""

from collections import Counter
from itertools import combinations, permutations, product
from math import factorial, prod
from random import Random

from verify_peripheral_socket_run_counts import partitions


def vertex_orders(n):
    return tuple(combinations(range(n), 2)) + tuple((v, v) for v in range(n))


def multiplicities(word, naming):
    edges = (tuple(sorted((naming[u], naming[v]))) for u, v in zip(word, word[1:] + word[:1]))
    counts = Counter(edges)
    return tuple(counts[pair] for pair in vertex_orders(len(naming)))


def local_pairings(ends):
    if not ends:
        yield ()
        return
    first = ends[0]
    for i in range(1, len(ends)):
        for rest in local_pairings(ends[1:i] + ends[i+1:]):
            yield ((first, ends[i]),) + rest


def dart_lists(n, mult):
    at_vertex = [[] for _ in range(n)]
    end = 0
    for (a, b), copies in zip(vertex_orders(n), mult):
        for _ in range(copies):
            at_vertex[a].append(end)
            at_vertex[b].append(end + 1)
            end += 2
    return at_vertex


def circuits(pairings):
    turn = {}
    for a, b in (pair for local in pairings for pair in local):
        turn[a] = b
        turn[b] = a
    unused = set(turn)
    classes = {}
    count = 0
    while unused:
        dart = next(iter(unused))
        while dart in unused:
            for end in (dart, dart ^ 1):
                unused.remove(end)
                classes[end] = count
            dart = turn[dart ^ 1]
        count += 1
    return count, classes


def noncrossing(order, pairs):
    rank = {v: i for i, v in enumerate(order)}
    intervals = [sorted((rank[a], rank[b])) for a, b in pairs]
    return all(not (a < c < b < d or c < a < d < b) for (a, b), (c, d) in combinations(intervals, 2))


def planar_splice(orders):
    local = [list(zip(order[::2], order[1::2])) for order in orders]
    count, classes = circuits(local)
    while count > 1:
        for index, (order, pairs) in enumerate(zip(orders, local)):
            found = False
            for first, second in combinations(pairs, 2):
                a, b = first
                c, d = second
                if classes[a] == classes[c]:
                    continue
                retained = [pair for pair in pairs if pair not in (first, second)]
                for swap in ([(a, c), (b, d)], [(a, d), (b, c)]):
                    if noncrossing(order, retained + swap):
                        local[index] = retained + swap
                        found = True
                        break
                if found:
                    break
            if found:
                break
        else:
            raise AssertionError("No circuit merger in a connected graph")
        new_count, classes = circuits(local)
        assert new_count == count - 1
        count = new_count
    assert all(noncrossing(order, pairs) for order, pairs in zip(orders, local))


def verify_fibres():
    rng = Random(20261212)
    types = total = rotations = 0
    for n in range(1, 4):
        size = 3 * n
        names = list(permutations(range(n)))
        fibres = Counter()
        representatives = {}
        for word in partitions(size):
            if tuple(sorted(Counter(word).values())) != (3,) * n:
                continue
            key = min(multiplicities(word, name) for name in names)
            fibres[key] += 1
            representatives[key] = word
        assert sum(fibres.values()) == factorial(size) // (6 ** n * factorial(n))
        for key, count in fibres.items():
            word = representatives[key]
            identity = multiplicities(word, tuple(range(n)))
            vertex_aut = sum(multiplicities(word, name) == identity for name in names)
            dart_aut = vertex_aut * prod(factorial(x) for x in key) * 2 ** sum(key[-n:])
            ends = dart_lists(n, key)
            single = sum(circuits(turns)[0] == 1 for turns in product(*(local_pairings(v) for v in ends)))
            assert count * dart_aut == 2 * size * single
            for _ in range(20):
                for v in ends:
                    rng.shuffle(v)
                planar_splice(ends)
                rotations += 1
            types += 1
            total += count
    return types, total, rotations


def verify_masks():
    checked = 0
    for q, m in ((2, 4), (3, 6)):
        pairs = vertex_orders(q)
        for pattern in product((False, True), repeat=len(pairs)):
            allowed = {edge for edge, present in zip(pairs, pattern) if present}
            entries = sum(1 if u == v else 2 for u, v in allowed)
            freq = Counter()
            for word in product(range(q), repeat=m):
                mask = sum(1 << i for i, (u, v) in enumerate(zip(word, word[1:]))
                           if tuple(sorted((u, v))) in allowed)
                freq[mask] += 1
            for mask in range(1 << (m-1)):
                constrained = mask.bit_count()
                count = sum(value for obs, value in freq.items() if obs & mask == mask)
                assert count * count <= q ** (2*(m-constrained)) * entries ** constrained
                checked += 1
    return checked


if __name__ == "__main__":
    types, words, rotations = verify_fibres()
    print(f"{words} triple partitions on {types} graph types, {rotations} planar splice tests, "
          f"{verify_masks()} adjacency masks")
