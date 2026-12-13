"""Construct and read back the coarse two-bank order, with independent lift choices."""

from itertools import permutations
from random import Random


def as_cycle(order):
    result = [0] * len(order)
    for u, v in zip(order, order[1:] + order[:1]):
        result[u] = v
    return result


def orbit(rotation, root):
    result = [root]
    while rotation[result[-1]] != root:
        result.append(rotation[result[-1]])
    return result


def components(s, u):
    comp = {}
    for x in range(len(s)):
        if x in comp:
            continue
        comp[x] = x
        stack = [x]
        while stack:
            a = stack.pop()
            for b in (s[a], u[a]):
                if b not in comp:
                    comp[b] = x
                    stack.append(b)
    return comp


def realize(white_order):
    h = len(white_order)
    g = 2*h + 1
    r = [0] + list(range(h + 1, g)) + list(range(1, h + 1))
    p = as_cycle([0] + list(range(1, h + 1)) + list(range(2*h, h, -1)))
    s = [p[b] for b in r]
    first = [i + 1 for i in white_order]
    count_before = g + 1
    while True:
        k = as_cycle([0] + first + [r[b] for b in reversed(first)])
        u = [r[b] for b in k]
        comp = components(s, u)
        count = len(set(comp.values()))
        assert count < count_before
        count_before = count
        if count == 1:
            break
        j = next(i for i, b in enumerate(first) if comp[b] != comp[r[b]])
        first[j] = r[first[j]]

    t = [u[b] for b in s]
    zero = next(i for i, b in enumerate(s) if i == b)
    numerical_order = orbit(t, zero)
    assert len(numerical_order) == g
    label = {b:i for i, b in enumerate(numerical_order)}
    rn = [label[r[b]] for b in numerical_order]
    pn = [(-b) % g for b in rn]
    kn = [0] * g
    for j, b in enumerate(pn):
        kn[(b + 1) % g] = j
    assert pn == [label[p[b]] for b in numerical_order]
    assert kn == [label[k[b]] for b in numerical_order]
    f = next(j for j, b in enumerate(rn) if j == b)
    black = orbit(pn, f)[1:h + 1]
    white = orbit(kn, f)[1:h + 1]
    pair_names = {a:i for i, b in enumerate(black) for a in (b, rn[b])}
    assert tuple(pair_names[a] for a in white) == white_order
    return rn, black, white


def check_lift(r, black, white, d, rng):
    g = len(r)
    h = len(black)
    n = d*g
    fixed = next(i for i, j in enumerate(r) if i == j)
    phases = [0] * g
    for i in black:
        phases[i] = phases[r[i]] = rng.randrange(d)
    phases[fixed] = (-sum(phases) - g) % d
    lifted_r = [r[q] + g*((phases[q] - j) % d) for j in range(d) for q in range(g)]
    lifted_b = [(a + g) % n for a in lifted_r]
    lifted_p = [(-a) % n for a in lifted_r]
    lifted_k = [0]*n
    for a, b in enumerate(lifted_p):
        lifted_k[(b + 1) % n] = a
    pair_sites = {}
    for q in black:
        a = q + g*rng.randrange(d)
        b = lifted_b[a]
        assert lifted_b[b] == a
        pair_sites[q] = pair_sites[r[q]] = (a,b)

    for rotation, half in ((lifted_p, black), (lifted_k, white)):
        order = orbit(rotation, fixed + g*rng.randrange(d))
        assert len(order) == n
        root_row = [a % g for a in order[:g]]
        assert root_row[1:h+1] == half
        assert [a % g for a in order] == root_row*d
        position = {a:i for i,a in enumerate(order)}
        for col, q in enumerate(half, 1):
            site = next(a for a in pair_sites[q] if a % g == q)
            row, actual_col = divmod(position[site], g)
            assert actual_col == col
            chosen_row = rng.randrange(d)
            transposed = col*d + row
            shifted = col*d + ((transposed % d + chosen_row - row) % d)
            final = (shifted % d)*g + shifted//d
            assert final == chosen_row*g + col


def main():
    rng = Random(6178)
    for h in range(1, 8):
        count = 0
        for order in permutations(range(h)):
            r, black, white = realize(order)
            check_lift(r, black, white, 3, rng)
            check_lift(r, black, white, 7, rng)
            count += 1
        print(f"{h} pairs, {count} permutations, both lifted banks verified")


if __name__ == "__main__":
    main()
