"""Exhaust the Latin-square time masks and translated physical columns at orders 2 and 3."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import factorial


def square_columns(d, perms):
    # Enumerate by rows, independently of the column masks.
    for rows in product(perms, repeat=d):
        columns = tuple(zip(*rows))
        if all(len(set(column)) == d for column in columns):
            yield columns


def physical_columns(square, time_mask, d):
    return tuple(tuple((column[t] - a) % d for t in time_mask[a])
                 for a, column in enumerate(square))


def check_order(d):
    perms = tuple(permutations(range(d)))
    masks = tuple(product(perms, repeat=d))
    squares = tuple(square_columns(d, perms))
    assert len(squares) == {2: 2, 3: 12}[d]
    images = []
    multiplicities = Counter()
    for mask in masks:
        rows = frozenset(physical_columns(square, mask, d) for square in squares)
        assert len(rows) == len(squares)
        images.append(rows)
        multiplicities.update(rows)
    # This singleton check gives the averaging identity for every joint stock.
    assert set(multiplicities) == set(masks)
    assert set(multiplicities.values()) == {len(squares)}

    local = [perms[:1], perms[1::2]]
    if d == 3:
        local.append((perms[0], perms[3], perms[4]))
    cartesian = frozenset(product(*local))
    coupled = frozenset(columns for columns in masks if columns[0][0] == columns[1][0])
    assert all({columns[a] for columns in coupled} == set(perms) for a in range(d))
    assert 0 < len(coupled) < len(masks)

    def scores(stock):
        result = tuple(len(image & stock) for image in images)
        expected = Fraction(len(squares) * len(stock), factorial(d) ** d)
        assert Fraction(sum(result), len(masks)) == expected
        # Masks are lexicographically ordered. Choose the first maximizer reproducibly.
        best = result.index(max(result))
        assert result[best] >= expected
        hits = [square for square in squares if physical_columns(square, masks[best], d) in stock]
        assert len(hits) == result[best]
        return result, best, hits

    left, a, la = scores(cartesian)
    right, b, lb = scores(coupled)
    if d == 2:
        for subset in range(1 << len(masks)):
            scores(frozenset(rec for i, rec in enumerate(masks) if subset & (1 << i)))

    # Each cluster has its own time-mask tuple. Check all mask-pair scores
    # against an explicit two-cluster Latin test at d=2, and the best at both orders.
    pair_scores = [u * v for u, v in product(left, right)]
    if d == 2:
        direct = [sum(physical_columns(x, u, d) in cartesian and
                      physical_columns(y, v, d) in coupled for x, y in product(squares, repeat=2))
                  for u, v in product(masks, repeat=2)]
        assert direct == pair_scores
    expected_pair = Fraction(len(squares) ** 2 * len(cartesian) * len(coupled), len(masks) ** 2)
    assert Fraction(sum(pair_scores), len(pair_scores)) == expected_pair
    best_pair = {(physical_columns(x, masks[a], d), physical_columns(y, masks[b], d))
                 for x, y in product(la, lb)}
    assert len(best_pair) == max(pair_scores)
    return len(masks), len(squares), len(cartesian), left[a], len(coupled), right[b], len(best_pair)


if __name__ == '__main__':
    for order in (2, 3):
        masks, squares, cart_size, cart_hits, joint_size, joint_hits, pair = check_order(order)
        print(f"d={order}: {squares} Latin squares, {masks} masks; "
              f"best hits {cart_hits}/{cart_size} Cartesian and {joint_hits}/{joint_size} coupled; "
              f"{pair} two-cluster hits")
