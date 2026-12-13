"""Verify the exact fibre of the identity outgoing ribbon dipole."""

from collections import deque
from itertools import permutations, product


def rotation(sites):
    return dict(zip(sites, sites[1:] + sites[:1]))


def candidate(h, first_half):
    # The involution r exchanges i and -i and fixes 0.
    pairs = list(range(1, h + 1))
    p = rotation([0] + pairs + [-i for i in reversed(pairs)])
    k = rotation([0] + first_half + [-i for i in reversed(first_half)])
    s = {i: p[-i] for i in p}
    u = {i: -k[i] for i in k}
    assert all(s[s[i]] == u[u[i]] == i for i in p)
    t = {i: u[s[i]] for i in p}
    origin = next(i for i in p if s[i] == i)
    labels = {}
    i = origin
    while i not in labels:
        labels[i] = len(labels)
        i = t[i]
    if len(labels) != 2*h + 1:
        return None
    numbered_r = [0] * len(labels)
    for i, label in labels.items():
        assert labels[s[i]] == (-label) % len(labels)
        numbered_r[label] = labels[-i]
    return tuple(numbered_r)


def white_list(first_half):
    full = first_half + [-i for i in reversed(first_half)]
    return [i for i in full if i > 0]


def verify(h):
    all_indices = list(range(1, h + 1))
    accepted = set()
    for letters in product("LR", repeat=h):
        unused = deque(all_indices)
        first_half = []
        mate = "R"
        for letter in letters:
            first_half.append(unused.popleft() if letter == "L" else -unused.pop())
            if mate == "C":
                mate = letter
            elif mate == letter:
                mate = "C"
        assert white_list(first_half) == all_indices
        numbered_r = candidate(h, first_half)
        assert (numbered_r is not None) == (mate != "C")
        if numbered_r is not None:
            assert numbered_r not in accepted
            accepted.add(numbered_r)
    assert len(accepted) == (2**(h + 1) + (-1)**h) // 3

    if h <= 5:
        # Independent universe: all full cycles reversed by r, started at 0.
        matching_orders = set()
        for order in permutations(all_indices):
            for signs in product((1, -1), repeat=h):
                first_half = [i*sign for i, sign in zip(order, signs)]
                if white_list(first_half) != all_indices:
                    continue
                numbered_r = candidate(h, first_half)
                if numbered_r is not None:
                    matching_orders.add(numbered_r)
        assert matching_orders == accepted
    return len(accepted)


if __name__ == "__main__":
    for width in range(1, 13):
        print(f"{width} pairs, {verify(width)} identity-end archives")
