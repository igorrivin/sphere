"""Check sparse row completion and the negative-dependency coupling."""

from fractions import Fraction
from itertools import combinations, permutations, product
from math import exp, factorial
from random import Random


def conflicts(event1, event2):
    return any(a == b and ((h == j) != (x == y))
               for a, h, x in event1 for b, j, y in event2)


def event_holds(table, event):
    return all(table[a][h] == value for a, h, value in event)


def force(table, event):
    result = [list(column) for column in table]
    for a, h, value in event:
        column = result[a]
        j = column.index(value)
        column[h], column[j] = column[j], column[h]
    return tuple(tuple(column) for column in result)


def edges(word):
    return {tuple(sorted(pair)) for row in word for pair in combinations(row, 2)}


def completed_rows(word, table, d):
    rows = []
    for obs in word:
        observed = {a: table[a][h] for a, h in obs}
        used = set(observed.values())
        if len(used) != len(obs):
            return None
        rest = iter(sorted(set(range(d)) - used))
        row = tuple(observed[a] if a in observed else next(rest) for a in range(d))
        assert set(row) == set(range(d))
        rows.append(row)
    return tuple(rows)


def check_small(d):
    rng = Random(3972 + d)
    columns = tuple(range(d))
    pattern = [columns, (0, 1), (1,), tuple(reversed(columns)), (0, 1)]
    stock = []
    for _ in range(35):
        word = tuple(tuple((a, rng.randrange(d)) for a in selected) for selected in pattern)
        stock.append(word)
    stock = set(stock)
    tables = list(product(permutations(columns), repeat=d))
    compat = dict.fromkeys(tables, 0)
    coupling_checks = 0

    for index, word in enumerate(stock):
        graph = edges(word)
        events = [((a, h, y), (b, j, y)) for (a, h), (b, j) in graph for y in columns]
        for table in tables:
            output = completed_rows(word, table, d)
            assert (output is None) == any(event_holds(table, event) for event in events)
            if output is not None:
                recovered = tuple(tuple((a, table[a].index(output[t][a])) for a in row)
                                  for t, row in enumerate(pattern))
                assert recovered == word
                compat[table] += 1

        if index < 2:
            for event in events:
                neighbours = [other for other in events if not conflicts(event, other)]
                multiplicity = {}
                for table in tables:
                    forced = force(table, event)
                    multiplicity[forced] = multiplicity.get(forced, 0) + 1
                    assert event_holds(forced, event)
                    assert all(not event_holds(table, other) or event_holds(forced, other)
                               for other in neighbours)
                    coupling_checks += 1
                assert len(multiplicity) * d**2 == len(tables)
                assert set(multiplicity.values()) == {d**2}
    return len(stock), len(tables), max(compat.values()), coupling_checks


def tall_columns():
    d = 64
    # Two columns visit every header in order. Repeating the observations
    # leaves precisely one conflict edge per header and the same derangements.
    rows = [((0, h), (1, h)) for h in range(d)] * 7
    graph = edges(rows)
    assert len(graph) == d and len({v for pair in graph for v in pair}) == 2*d
    a, b = 1, 0  # derangements of zero and one symbol
    for n in range(2, d + 1):
        a, b = b, (n-1) * (a + b)
    chance = Fraction(b, factorial(d))
    assert float(chance) >= exp(-4 * len(graph)/d)
    return float(chance)


if __name__ == "__main__":
    for order in (2, 3):
        words, masks, best, tests = check_small(order)
        print(f"d={order}: {words} joint words, {masks} masks, "
              f"best stock {best}, {tests} equal-fibre force checks")
    print(f"d=64: seven full repetitions give survival {tall_columns():.12f}")
