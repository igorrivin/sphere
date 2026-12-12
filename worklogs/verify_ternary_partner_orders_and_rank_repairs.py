"""Check matched power signatures and the rank/cycle formula for partner orders."""

from fractions import Fraction
from itertools import combinations, permutations, product
from random import Random


def rank(rows, prime):
    basis = {}
    for original in rows:
        row = [x % prime for x in original]
        for i in range(len(row)):
            if not row[i]:
                continue
            if i not in basis:
                factor = pow(row[i], -1, prime)
                basis[i] = [x * factor % prime for x in row]
                break
            factor = row[i]
            row = [(x - factor*y) % prime for x, y in zip(row, basis[i])]
    return len(basis)


def step(matrix, vector, p=3):
    return tuple(sum(a*b for a, b in zip(row, vector)) % p for row in matrix)


def matched(values, assignment):
    result = [None] * len(values)
    for i, v in enumerate(assignment):
        result[v] = values[i]
    return tuple(result)


def joint_operator(matrix, assignment, rng):
    """Construct valid primitive blocks with prescribed restriction and random red skew block."""
    n = len(matrix)
    raw = [[rng.randrange(3) for _ in range(n)] for _ in range(n)]
    a = [[(raw[i][k] - raw[k][i]) % 3 for k in range(n)] for i in range(n)]
    f = [[0] * n for _ in range(n)]
    green = [[0] * n for _ in range(n)]
    for i, v in enumerate(assignment):
        for k, w in enumerate(assignment):
            f[i][w] = (matrix[i][k] - a[i][k]) % 3
            green[v][w] = (matrix[i][k] - matrix[k][i] - a[i][k]) % 3
    return ([a[i] + f[i] for i in range(n)]
            + [[f[i][v] for i in range(n)] + green[v] for v in range(n)])


def check_seeds():
    rng = Random(81237)
    checked = 0
    for n, blocks in ((3, (3,)), (4, (4,)), (4, (2, 2)), (5, (3, 2)), (5, (1,)*5)):
        matrix = [[0] * n for _ in range(n)]
        offset = 0
        for size in blocks:
            for i in range(offset, offset + size - 1):
                matrix[i][i + 1] = 1
            offset += size
        assignment = rng.sample(range(n), n)
        operator = joint_operator(matrix, assignment, rng)
        pairs = tuple(combinations(range(n), 2))
        collisions = {pair: 0 for pair in pairs}
        cyclic_seed_found = False
        for seed in product(range(3), repeat=n):
            red = seed
            full = seed + matched(seed, assignment)
            powers = []
            for _ in range(n):
                assert full == red + matched(red, assignment)
                powers.append(red)
                red = step(matrix, red)
                full = step(operator, full)
            profiles = tuple(zip(*powers))
            for i, k in pairs:
                collisions[i, k] += profiles[i] == profiles[k]
            if rank(powers, 3) == n:
                cyclic_seed_found = True
                assert len(set(profiles)) == n
            checked += 1
        expected = sum(Fraction(count, 3**n)**2 for count in collisions.values())
        b = len(blocks)
        assert expected <= Fraction(3*b*b, 4) + Fraction(3*b, 8)
        assert cyclic_seed_found == (b == 1)
    return checked


def sign_matrix(order):
    positions = {label: i for i, label in enumerate(order)}
    return [[(positions[i] > positions[k]) - (positions[i] < positions[k])
             for k in range(len(order))] for i in range(len(order))]


def successors(order):
    extended = list(order) + [len(order)]
    return {a: extended[(i + 1) % len(extended)] for i, a in enumerate(extended)}


def check_rank_repairs():
    rng = Random(18277)
    checked = 0
    for n in range(1, 8):
        tau = rng.sample(range(n), n)
        reference = sign_matrix(tau)
        reference_succ = successors(tau)
        predecessor = {dest: source for source, dest in reference_succ.items()}
        for rho in permutations(range(n)):
            candidate = sign_matrix(rho)
            difference = [[x-y for x, y in zip(first, second)]
                          for first, second in zip(candidate, reference)]
            actual = successors(rho)
            relative = [predecessor[actual[v]] for v in range(n+1)]
            seen = set()
            cycles = 0
            for v in range(n+1):
                if v not in seen:
                    cycles += 1
                    while v not in seen:
                        seen.add(v)
                        v = relative[v]
            deficit = n+1-cycles
            assert rank(difference, 3) == rank(difference, 5) == deficit
            cuts = {x for x in range(n) if actual[x] != reference_succ[x]}
            assert len(cuts) <= 2*deficit
            blocks = []
            run = []
            for x in tau:
                run.append(x)
                if x in cuts or x == tau[-1]:
                    blocks.append(tuple(run))
                    run = []
            assert len(blocks) <= 1+2*deficit
            blocks.sort(key=lambda piece: rho.index(piece[0]))
            assert tuple(x for piece in blocks for x in piece) == rho
            checked += 1
    return checked


if __name__ == "__main__":
    print(f"{check_seeds()} shared ternary seeds tested on independent bank orderings.")
    print(f"{check_rank_repairs()} orders recovered by sparse interval repairs over two fields.")
