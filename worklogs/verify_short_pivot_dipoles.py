"""Check two facial clocks and consecutive short pivots in an arbitrary-width dipole."""

from argparse import ArgumentParser
from math import factorial
from itertools import permutations
from random import Random


def cycle(mapping, start=0):
    result = []
    cursor = start
    while cursor not in result:
        result.append(cursor)
        cursor = mapping[cursor]
    return result


def rotate_to(word, item):
    j = word.index(item)
    return word[j:] + word[:j]


def insert_pair(mapping, position):
    n = len(mapping)
    new = list(mapping) + [n + 1, mapping[position]]
    new[position] = n
    return new


def verify(mapping):
    n = len(mapping)
    assert len(cycle(mapping)) == n
    shifted = [(i + 1) % n for i in mapping]
    assert len(cycle(shifted)) == n
    # A dart is (band, vertex index, end). A and B in the mathematical row
    # denote the second ends of the a and b bands.
    inverse = [mapping.index(i) for i in range(n)]
    word = [(name, i, end) for i in range(n)
            for name, end in (('a', 0), ('b', 0), ('c', 0), ('a', 1))]
    word.extend(dart for j in range(n)
                for dart in (('b', j, 1), ('c', inverse[j], 1)))
    location = {dart: j for j, dart in enumerate(word)}
    successor = [(location[(name, i, 1-end)] + 1) % (6*n) for name, i, end in word]
    faces = [cycle(successor, 0), cycle(successor, 1)]
    assert set(faces[0]).isdisjoint(faces[1]) and all(len(f) == 3*n for f in faces)
    projected = [rotate_to([word[k][1] for k in face if word[k][0] == 'b'], 0)
                 for face in faces]
    assert projected == [cycle(shifted), cycle(inverse)]
    for i in range(n):
        w = rotate_to(word, ('a', i, 0))
        a = w.index(('a', i, 1))
        b = w.index(('b', i, 0))
        big_b = w.index(('b', i, 1))
        assert 0 < b < a < big_b and w[1:a] == [('b', i, 0), ('c', i, 0)]
        first, second = w[1:b], w[b+1:a]
        third, fourth = w[a+1:big_b], w[big_b+1:]
        word = second + first + fourth + third
    assert len(word) == 2*n and all(name == 'c' for name, _, _ in word)
    return True


if __name__ == '__main__':
    args = ArgumentParser(description=__doc__)
    args.add_argument('--through', type=int, default=7)
    args.add_argument('--large', type=int, default=101)
    opts = args.parse_args()
    for size in range(1, opts.through+1, 2):
        count = sum(verify(p) for p in permutations(range(size))
                    if len(cycle(p)) == size and len(cycle([(v+1) % size for v in p])) == size)
        assert count == 2*factorial(size-1)//(size+1)
        print(f'{size} data arms: checked {count} distinct rooted two-face inputs')
    rng = Random(291)
    mapping = [0]
    while len(mapping) < opts.large:
        mapping = insert_pair(mapping, rng.randrange(len(mapping)))
    assert verify(mapping)
    print(f'Checked all {len(mapping)} short pivots on the recursively enlarged input.')
