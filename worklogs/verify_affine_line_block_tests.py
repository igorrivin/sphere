"""Check sparse line fits, reciprocal swap partners, and balanced-partition counting."""

from collections import Counter
from itertools import combinations
from math import ceil, factorial, log
from random import Random


def reciprocal_order(p):
    pairs = {tuple(sorted({x, pow(x, -1, p)})) for x in range(1, p)}
    return [x for pair in sorted(pairs) for x in pair]


def select_lines(p, selected, rng):
    forbidden = {0}
    forbidden.update(pow(x, -1, p) for part in selected for x in part)
    lines = set()
    assignments = []
    for part in selected:
        while True:
            a, d = rng.randrange(1, p), rng.randrange(p)
            if (a, d) in lines:
                continue
            values = [(a * x + d) % p for x in part]
            if forbidden.isdisjoint(values):
                break
        assignments.append((a, d, tuple(zip(part, values))))
        lines.add((a, d))
        forbidden.update(values)
    return assignments


def line_load(p, sites):
    return max(max(Counter((y - a * x) % p for x, y in sites).values()) for a in range(p))


def sparse_instance(p, width, hits, rng):
    order = reciprocal_order(p)
    q = len(order) // width
    assert q * hits ** 2 <= p / 12
    used = order[:q * width]
    rng.shuffle(used)
    parts = [used[start:start + width] for start in range(0, len(used), width)]
    selected = [rng.sample(part, hits) for part in parts]
    fitted = select_lines(p, selected, rng)
    perm = {x: pow(x, -1, p) for x in order}
    moved = set()
    for a, d, assignments in fitted:
        for x, y in assignments:
            z = pow(y, -1, p)
            assert {x, z}.isdisjoint(moved) and x != z
            moved.update((x, z))
            perm[x], perm[z] = perm[z], perm[x]
            assert perm[x] == (a * x + d) % p == y
            assert perm[z] == pow(x, -1, p)
    assert len(moved) == 2 * q * hits
    assert set(perm) == set(perm.values()) == set(order)
    assert all(sum(perm[x] == (a * x + d) % p for x in block) >= hits
               for block, (a, d, _) in zip(parts, fitted))
    load = line_load(p, perm.items())
    assert load <= 2 + 2 * hits + 3 * ceil(12 * log(p))
    return load


def balanced_parts(remaining, width):
    if not remaining:
        yield ()
        return
    first, *tail = remaining
    for additional in combinations(tail, width - 1):
        part = (first,) + additional
        rest = tuple(x for x in tail if x not in part)
        for other in balanced_parts(rest, width):
            yield (part,) + other


def check_allowed_sets():
    # Exact independent-b-subsets estimate before its exponential simplification.
    checks = 0
    for size, width in ((6, 2), (6, 3), (8, 2), (8, 4)):
        items = tuple(range(size))
        sample = list(balanced_parts(items, width))
        subsets = list(combinations(items, width))
        q = size // width
        assert len(sample) == factorial(size) // (factorial(width) ** q * factorial(q))
        for seed in range(12):
            rng = Random(seed)
            permitted = {s for s in subsets if rng.randrange(3) != 0}
            good = sum(all(s in permitted for s in partition) for partition in sample)
            assert good * factorial(q) <= len(permitted) ** q
            checks += 1
    return checks


if __name__ == "__main__":
    rng = Random(20261212)
    loads = [sparse_instance(p, width, hits, rng) for p, width, hits in
             ((101, 17, 1), (251, 52, 2), (509, 117, 3), (1009, 123, 3), (2003, 199, 4))]
    print(f"{check_allowed_sets()} balanced list counts; sparse fits checked through 2,002 sites, "
          f"maximal affine-line loads {loads}")
