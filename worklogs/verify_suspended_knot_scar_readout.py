"""Read the unknown cuff matching from just its directed cap orbits and binary marks."""

from functools import cache
from itertools import permutations, product
from random import Random


def circles(permutation):
    visited = set()
    for i in range(len(permutation)):
        if i in visited:
            continue
        orbit = []
        x = i
        while x not in visited:
            visited.add(x)
            orbit.append(x)
            x = permutation[x]
        assert x == i
        yield tuple(orbit)


def primitive_word(word):
    for d in range(1, len(word) + 1):
        if len(word) % d == 0 and word[:d] * (len(word) // d) == word:
            normalized = min(word[i:d] + word[:i] for i in range(d))
            return normalized
    raise AssertionError("missing period")


@cache
def necklaces(length):
    found = set()
    for word in product((0, 1), repeat=length):
        normalized = primitive_word(word)
        if len(normalized) == length:
            found.add(normalized)
    return sorted(found)


def prepare(partners, motion, signs):
    width = len(partners)
    bit = [0] * (2 * width)
    transport = [0] * (2 * width)
    assigned = {}
    for orbit in circles(motion):
        n = len(orbit)
        index = assigned.get(n, 0)
        if index == len(necklaces(n)):
            return None
        label = necklaces(n)[index]
        assigned[n] = index + 1
        for i, value in zip(orbit, label):
            a, b = i, width + partners[i]
            x, y = motion[i], width + partners[motion[i]]
            bit[a] = bit[b] = value
            transport[a], transport[b] = (y, x) if signs[i] else (x, y)
    return transport, bit


def decode(transport, bits):
    grouped = {}
    mate = {}
    for orbit in circles(transport):
        values = tuple(bits[i] for i in orbit)
        label = primitive_word(values)
        n = len(label)
        if len(orbit) == 2 * n:
            for i, v in enumerate(orbit):
                mate[v] = orbit[(i + n) % len(orbit)]
        else:
            assert len(orbit) == n
            shift = next(i for i in range(n) if values[i:] + values[:i] == label)
            grouped.setdefault(label, []).append(orbit[shift:] + orbit[:shift])
    for paired in grouped.values():
        assert len(paired) == 2
        for a, b in zip(*paired):
            mate[a] = b
            mate[b] = a
    width = len(transport) // 2
    assert all(mate[mate[i]] == i for i in range(2 * width))
    return tuple(mate[i] - width for i in range(width))


def main():
    count = 0
    for width in range(1, 5):
        for pi in permutations(range(width)):
            for motion in permutations(range(width)):
                for signs in product((0, 1), repeat=width):
                    marked = prepare(pi, motion, signs)
                    if marked is not None:
                        assert decode(*marked) == pi
                        count += 1
    rng = Random(20261212)
    for length in (5, 6, 7, 8):
        group_count = len(necklaces(length))
        for trial in range(10):
            width = length * group_count
            pi = tuple(rng.sample(range(width), width))
            shuffled = rng.sample(range(width), width)
            motion = [0] * width
            for start in range(0, width, length):
                orbit = shuffled[start : start + length]
                for current, following in zip(orbit, orbit[1:] + orbit[:1]):
                    motion[current] = following
            signs = [rng.randrange(2) for _ in range(width)]
            assert decode(*prepare(pi, motion, signs)) == pi
            count += 1
    print(
        f"Recovered the matching in {count} marked cuff motions, through {width} contacts"
    )


if __name__ == "__main__":
    main()
