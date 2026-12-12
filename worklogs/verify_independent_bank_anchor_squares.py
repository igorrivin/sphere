"""Check opposite leaf orders for the meridians and the longitude words."""

from collections import Counter
from itertools import combinations, product
from math import comb, factorial, prod
from random import Random

from verify_adjacent_bank_square_fillings import prufer_tree


def prune(edges):
    live = list(edges)
    while live:
        degree = Counter(v for edge in live for v in edge)
        edge = next(edge for edge in live if any(degree[v] == 1 for v in edge))
        a, b = edge
        if degree[a] != 1:
            a, b = b, a
        yield a, b, edge
        live.remove(edge)


def perimeter(a, b, u, v):
    return ((a, u), (b, u), (b, v), (a, v))


def check_two_trees(n, g, R, A, turns, anchors):
    dummy = g
    squares = {}
    for edge in A:
        squares["anchor", edge] = perimeter(*edge, dummy, anchors[edge])
    for edge in R:
        for turn in turns[edge]:
            squares[edge, turn] = perimeter(*edge, *turn)
    retained = {0} | {bank for edge in A for bank in edge}
    assert len(squares) == (n-1) * (g-1) + len(retained) - 1
    graph_edges = set(product(range(n), range(g))) | {(a, dummy) for a in retained}
    tree_edges = {(0, u) for u in range(g + 1)}
    tree_edges |= {(a, dummy if a in retained else 0) for a in range(1, n)}
    assert tree_edges <= graph_edges and len(graph_edges - tree_edges) == len(squares)
    counts = Counter(s for ends in squares.values() for s in ends)

    def kill(name, socket):
        assert counts[socket] == 1 and socket in squares[name]
        counts.subtract(squares.pop(name))

    for leaf, _, edge in prune(A):
        kill(("anchor", edge), (leaf, dummy))
    for bank, _, edge in prune(R):
        for leaf, _, turn in prune(turns[edge]):
            kill((edge, turn), (bank, leaf))
    assert not squares and not any(counts.values())

    # Contract the reference bank and one chosen socket in each other bank.
    # Traverse the tree from bank 0 and propagate its common row letter.
    done = {0}
    while len(done) < n:
        edge = next(e for e in R if sum(a in done for a in e) == 1)
        old, new = sorted(edge, key=lambda a: a not in done)
        known = {0}
        while len(known) < g:
            turn = next(t for t in turns[edge] if sum(u in known for u in t) == 1)
            s, t = sorted(turn, key=lambda u: u not in known)
            # The relation has equal outer letters and one new row difference.
            assert perimeter(old, new, s, t) == ((old,s), (new,s), (new,t), (old,t))
            known.add(t)
        done.add(new)
    tied = {a for a in range(n) if any((a, u) in tree_edges for u in range(g))}
    assert tied == {0} | (set(range(n)) - retained)
    while len(tied) < n:
        a, b = next(e for e in A if sum(v in tied for v in e) == 1)
        assert anchors[a, b] in range(g)
        tied.update((a, b))


def square_completion(n, g):
    edges = tuple(product(range(n), range(g)))
    rectangles = [set(perimeter(a, b, u, v)) for a, b in combinations(range(n), 2)
                  for u, v in combinations(range(g), 2)]
    total = 0
    for seed in combinations(edges, n + g - 1):
        reached = {(0, 0)}
        for _ in range(n + g):
            for a, u in seed:
                if (0, a) in reached or (1, u) in reached:
                    reached.update(((0, a), (1, u)))
        if len(reached) != n + g:
            continue
        known = set(seed)
        added = []
        while len(known) < n*g:
            rect = next(s for s in rectangles if len(s - known) == 1)
            pivot, = rect - known
            known.add(pivot)
            added.append((pivot, rect))
        counts = Counter(v for _, rect in added for v in rect)
        for pivot, rect in reversed(added):
            assert counts[pivot] == 1
            counts.subtract(rect)
        total += 1
    assert total == n ** (g-1) * g ** (n-1)
    return total


def multiset_readings(row_types, n, retained):
    unnamed = sorted(set(range(1, n)) - retained)
    named = sorted(retained - {0})
    fibres = Counter()
    for data in product(range(row_types), repeat=n - 1):
        rows = (0,) + data
        key = tuple(rows[i] for i in named), tuple(sorted(rows[i] for i in unnamed))
        fibres[key] += 1
    for (_, multiset), count in fibres.items():
        repeats = Counter(multiset).values()
        assert count == factorial(len(unnamed)) // prod(factorial(m) for m in repeats)
    assert len(fibres) == row_types**len(named) * comb(row_types+len(unnamed)-1, len(unnamed))
    return len(fibres)


def main():
    rng = Random(61029)
    samples = 0
    for n, g in [(3, 2), (4, 3), (7, 5), (17, 9)]:
        for _ in range(50):
            tree = lambda k: prufer_tree(rng.choices(range(k), k=k-2), k)
            R, A = tree(n), tree(n)
            turns = {e: tree(g) for e in R}
            anchors = {e: rng.randrange(g) for e in A}
            check_two_trees(n, g, R, A, turns, anchors)
            samples += 1
            for k in sorted({1, n // 2, n - 1}):
                retained = [0, *rng.sample(range(1, n), k - 1)]
                sparse = [] if k == 1 else [(retained[a], retained[b]) for a, b in tree(k)]
                check_two_trees(n, g, R, sparse, turns, {e: rng.randrange(g) for e in sparse})
                samples += 1
    seeds = sum(square_completion(n, g) for n, g in [(2, 2), (2, 4), (3, 3), (3, 4)])
    fibres = sum(multiset_readings(types, 5, {0, *others})
                 for types in (2, 6) for k in range(5) for others in combinations(range(1, 5), k))
    print(f"{fibres} numerical-record fibres; {samples} independent anchor/comparison systems; {seeds} complete "
          "spanning-tree seeds with triangular square words and meridian elimination")


if __name__ == "__main__":
    main()
