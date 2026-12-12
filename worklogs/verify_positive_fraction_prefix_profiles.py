"""Check the one-seed, positive-fraction profile test over the ternary field."""

from collections import Counter
from itertools import combinations, product
from random import Random


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def multiplied(a, b):
    transposed = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) % 3 for col in transposed] for row in a]


def power(a, n):
    ans = identity(len(a))
    while n:
        if n & 1:
            ans = multiplied(ans, a)
        a = multiplied(a, a)
        n //= 2
    return ans


def difference(a, b):
    return [[(x-y) % 3 for x, y in zip(row, other)] for row, other in zip(a, b)]


def rank(a):
    rows = [list(row) for row in a]
    top = 0
    for j in range(len(rows[0])):
        pivot = next((i for i in range(top, len(rows)) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[top], rows[pivot] = rows[pivot], rows[top]
        inv = rows[top][j]
        rows[top] = [(inv*x) % 3 for x in rows[top]]
        for i in range(top+1, len(rows)):
            scale = rows[i][j]
            rows[i] = [(x-scale*y) % 3 for x, y in zip(rows[i], rows[top])]
        top += 1
    return top


def truncated(a, h):
    acc = identity(len(a))
    for s in range(1, h):
        acc = multiplied(acc, difference(power(a, 3**s), a))
    return acc


def check(a, h):
    m = len(a)
    ranks = {}
    for i, j in combinations(range(m), 2):
        row = [[(int(k == i)-int(k == j)) % 3 for k in range(m)]]
        rows = []
        for _ in range(m):
            rows.append(row[0])
            row = multiplied(row, a)
        ranks[i, j] = rank(rows)

    image = truncated(a, h)
    representatives = list({tuple(row): i for i, row in enumerate(image)}.values())
    assert len(representatives) >= rank(image)
    for pair in combinations(sorted(representatives), 2):
        assert ranks[pair] >= h

    hits = Counter()
    min_energy = m*m + 1
    for x in product(range(3), repeat=m):
        col = [[v] for v in x]
        levels = []
        for _ in range(m):
            levels.append([v for v, in col])
            col = multiplied(a, col)
        sig = list(zip(*levels))
        for i, j in ranks:
            if sig[i] == sig[j]:
                hits[i, j] += 1
        clusters = Counter(sig[i] for i in representatives)
        min_energy = min(min_energy, sum(v*v for v in clusters.values()))
    for pair, d in ranks.items():
        assert hits[pair] == 3**(m-d)
    n = len(representatives)
    assert 3**h * (min_energy-n) <= n*(n-1)


def check_observed_rank(n, h, rng):
    a0 = [[rng.randrange(3) for _ in range(n)] for _ in range(n)]
    a = difference(a0, zip(*a0))
    f = [[rng.randrange(3) for _ in range(n)] for _ in range(n)]
    skew = difference(f, zip(*f))
    bg = [[(x+y) % 3 for x, y in zip(i, j)] for i, j in zip(a, skew)]
    p = [[(x+y) % 3 for x, y in zip(i, j)] for i, j in zip(a, f)]
    green_order = rng.sample(range(n), n)
    observed = [a[i]+[f[i][j] for j in green_order] for i in range(n)]
    observed += [[f[j][i] for j in range(n)]+[bg[i][j] for j in green_order]
                 for i in green_order]
    obs_l = truncated(observed, h)
    assert rank(multiplied(obs_l, obs_l)) <= 2*rank(truncated(p, h))


def main():
    rng = Random(123246)
    count = 0
    for n in range(2, 6):
        for h in (1, 2, 3, 4):
            for _ in range(3):
                check([[rng.randrange(3) for _ in range(n)] for _ in range(n)], h)
                count += 1
    for n in range(2, 12):
        for _ in range(7):
            a = rng.randrange(3)
            matrix = [[rng.randrange(3) if i > j else a*int(i == j)
                       for j in range(n)] for i in range(n)]
            missing = sum(matrix[i][i-1] == 0 for i in range(1, n))
            for h in range(1, 6):
                assert rank(truncated(matrix, h)) >= n-(missing+1)*(h-1)
    for n in range(2, 9):
        for h in (1, 2, 3, 4):
            for _ in range(3):
                check_observed_rank(n, h, rng)
    print(f"{count} matrix/degree instances over all ternary seeds; 350 triangular minor "
          "bounds and 84 observed skew-adjoint rank checks.")


if __name__ == "__main__":
    main()
