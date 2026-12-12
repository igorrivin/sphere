"""Check pivot windows, the column obstruction, and exact recovery from sharp seeds."""

from itertools import permutations
from math import gcd
from random import Random


def cycles(p):
    used = set()
    out = []
    for a in range(len(p)):
        if a in used:
            continue
        c = []
        while a not in used:
            used.add(a)
            c.append(a)
            a = p[a]
        out.append(c)
    return out


def ppower(p, power):
    result = [None] * len(p)
    for circle in cycles(p):
        for pos, a in enumerate(circle):
            result[a] = circle[(pos+power) % len(circle)]
    return result


def restore(theta, exponent, seeds):
    columns = cycles(theta)
    owner = {site: i for i, col in enumerate(columns) for site in col}
    out = [None]*len(theta)
    col_to = {}
    col_from = {}
    for a, b in seeds:
        g, j = owner[a], owner[b]
        assert g not in col_to and j not in col_from and g != j
        col_to[g] = j
        col_from[j] = g
        for _ in columns[g]:
            out[a] = b
            a, b = theta[a], theta[b]
    for g, col in enumerate(columns):
        if g in col_from:
            continue
        path = [g]
        while path[-1] in col_to:
            path.append(col_to[path[-1]])
        d, h = len(path), len(col)
        assert exponent % d == 0 and gcd(exponent//d, h) == 1
        step = pow(exponent//d, -1, h) if h > 1 else 0
        for i, a in enumerate(col):
            end = a
            for _ in range(d-1):
                end = out[end]
            assert out[end] is None
            out[end] = col[(i+step) % h]
    assert sorted(out) == list(range(len(theta)))
    return tuple(out)


def check(p, exponent, rng):
    theta = ppower(p, exponent)
    original = cycles(p)
    cols = cycles(theta)
    owner = {site: i for i, col in enumerate(cols) for site in col}
    seeds = []
    for c in original:
        rot = rng.randrange(len(c))
        c = c[rot:]+c[:rot]
        d = gcd(len(c), exponent)
        h = len(c)//d
        step = pow(exponent//d, -1, h) if h > 1 else 0
        used = set()
        seed_edges = set()
        for end, v in enumerate(c):
            if end < d-1:
                seeds.append((v, p[v]))
                seed_edges.add((owner[v], owner[p[v]]))
                window = [v]
            else:
                start = end-d+1
                window = c[start:end+1]
                dest = c[start]
                for _ in range(step):
                    dest = theta[dest]
                assert dest == p[v]
                assert owner[window[0]] == owner[p[v]]
            assert window[-1] == v and not (set(window[:-1])-used)
            assert len(window) == len(set(window))
            used.add(v)
        assert len(seed_edges) == d-1
    assert len(seeds) == len(cols)-len(original)
    rng.shuffle(seeds)
    assert restore(theta, exponent, seeds) == tuple(p)


def main():
    rng = Random(1618)
    count = 0
    for size in range(1, 8):
        for p in permutations(range(size)):
            for exponent in range(1, size+2):
                check(p, exponent, rng)
                count += 1
    for size in (24, 61, 128):
        for _ in range(20):
            check(rng.sample(range(size), size), rng.randrange(1, 1000), rng)
            count += 1
    print(f"{count} powers with randomly rooted triangular windows; full recovery from "
          "the sharp cross-column seed count in every case.")


if __name__ == "__main__":
    main()
