"""Check the transition-class filling orders and the cyclic last-column inverse."""

from collections import Counter, defaultdict
from itertools import permutations, product
from random import Random


def check_pivots(classes):
    for edge_ids in classes.values():
        rep, *rest = edge_ids
        words = [(rep,), *zip(edge_ids, rest)]
        counts = Counter(i for word in words for i in word)
        for pivot, word in zip(reversed(edge_ids), reversed(words)):
            assert counts[pivot] == 1 and pivot in word
            counts.subtract(word)
        assert not any(counts.values())


def finite_banks(rows):
    stations = defaultdict(list)
    for a, row in enumerate(rows):
        for i, u in enumerate(row):
            stations[u].append((row[i + 1 :], a, i))

    outgoing = defaultdict(list)
    incoming = defaultdict(list)
    for u, visits in stations.items():
        for tail, a, i in sorted(visits):
            v = rows[a][i - 1] if i else -1
            incoming[v, u].append((a, i))
            if tail:
                outgoing[u, tail[0]].append((a, i + 1))
    for a in sorted(range(len(rows)), key=lambda a: (rows[a], a)):
        outgoing[-1, rows[a][0]].append((a, 0))
    assert outgoing == incoming
    check_pivots(outgoing)


def cyclic_last_column(last):
    first = tuple(sorted(last))
    buckets = defaultdict(list)
    for i, u in enumerate(first):
        buckets[u].append(i)
    counts = Counter()
    successor = {}
    for i, v in enumerate(last):
        prev = buckets[v][counts[v]]
        successor[prev] = i
        counts[v] += 1

    incoming = defaultdict(list)
    outgoing = defaultdict(list)
    for i, u in enumerate(first):
        outgoing[u, first[successor[i]]].append(successor[i])
        incoming[last[i], u].append(i)
    assert outgoing == incoming
    check_pivots(incoming)

    seen = set()
    words = []
    for i in range(len(first)):
        if i in seen:
            continue
        letters = []
        j = i
        while j not in seen:
            letters.append(first[j])
            seen.add(j)
            j = successor[j]
        assert j == i
        word = tuple(letters)
        for k in range(1, len(word)):
            assert word[k:] + word[:k] != word
        words.append(word)

    rotations = []
    for word in words:
        for i, letter in enumerate(word):
            tail = word[i:] + word[:i]
            # For lengths p,q <= n, agreement for 2n positions implies
            # agreement for all positions by the elementary periodicity lemma.
            key = (tail * (2 * len(first) // len(tail) + 1))[: 2 * len(first)]
            rotations.append((key, word[i - 1]))
            assert key[0] == letter
    assert tuple(prev for _, prev in sorted(rotations)) == last
    return len(words)


def test_numbered_cycle(rows):
    g = max(max(row) for row in rows) + 1
    sentinel, separator = -2, -1
    word = tuple(x for a, row in enumerate(rows)
                 for x in ((sentinel if a == 0 else separator), *row))
    rotations = sorted(range(len(word)), key=lambda i: word[i:] + word[:i])
    last = tuple(word[i-1] for i in rotations)
    assert cyclic_last_column(last) == 1
    first = tuple(sorted(last))
    assert sum(x in range(g) for x in first) == sum(map(len, rows))
    assert all(v in range(g) for v, u in zip(last, first) if u == separator)
    # Material LF inverse from the unique separator, without the source rotation order.
    p = sorted(range(len(last)), key=lambda i: last[i])
    j = first.index(sentinel)
    recovered = []
    for _ in range(len(first)):
        recovered.append(first[j])
        j = p[j]
    assert tuple(recovered) == word


def main():
    finite = 0
    for g, r in [(2, 5), (3, 4), (4, 2)]:
        for rows in product(permutations(range(g)), repeat=r):
            finite_banks(rows)
            test_numbered_cycle(rows)
            finite += 1
    rng = Random(20261212)
    for _ in range(30):
        rows = tuple(tuple(rng.sample(range(15), 15)) for _ in range(100))
        finite_banks(rows)
        finite += 1
    cyclic = 0
    components = set()
    for n in range(1, 9):
        for last in product(range(3), repeat=n):
            components.add(cyclic_last_column(last))
            cyclic += 1
    print(f"{finite} ordered bank families and {cyclic} cyclic last columns "
          f"passed; between {min(components)} and {max(components)} data curves")


if __name__ == "__main__":
    main()
