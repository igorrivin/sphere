"""Verify both factorial first-handlebody families using permutations and free words."""

from argparse import ArgumentParser
from itertools import permutations
from math import factorial


def cycle(sites, entries):
    result = {z: z for z in sites}
    result.update(zip(entries, entries[1:] + entries[:1]))
    return result


def matching(sites, pairs):
    result = {z: z for z in sites}
    for a, b in pairs:
        assert a != b and result[a] == a and result[b] == b
        result[a], result[b] = b, a
    return result


def inverse(f):
    return {v: u for u, v in f.items()}


def compose(f, g):
    return {u: f[v] for u, v in g.items()}


def full_order(f):
    order = []
    u = 0
    while u not in order:
        order.append(u)
        u = f[u]
    assert u == 0 and len(order) == len(f)
    return order


def check_face_chords(face_order, chart):
    # Consecutive entries at each site are its minus and plus slot.
    position = {u: j for j, u in enumerate([0] + face_order[:0:-1])}
    intervals = [sorted((2 * position[u], 2 * position[v] + 1))
                 for u, v in chart.items()]
    for j, (a, b) in enumerate(intervals):
        assert all(not (a < c < b < d or c < a < d < b)
                   for c, d in intervals[:j])


def multiply(word, later):
    stack = list(word)
    for letter in later:
        if stack and stack[-1] == -letter:
            stack.pop()
        else:
            stack.append(letter)
    return tuple(stack)


def invert_word(word):
    return tuple(-letter for letter in reversed(word))


def check(sites, u, a, r, p_letters, face, black, white, t_goal, a_goal):
    t = compose(inverse(u), a)
    p = compose(inverse(a), r)
    k = compose(r, u)
    assert inverse(compose(t, p)) == k
    assert full_order(t) == face and full_order(p) == black
    assert full_order(k) == white
    check_face_chords(face, a)
    for z in sites:
        assert p_letters[r[z]] == invert_word(p_letters[z])
    t_words = {0: ()}
    a_words = {0: ()}
    for z in white:
        next_z = k[z]
        t_words[next_z] = multiply(t_words[z], invert_word(p_letters[next_z]))
    for z in black:
        next_z = p[z]
        a_words[next_z] = multiply(a_words[z], p_letters[z])
    assert t_words == t_goal and a_words == a_goal
    # Record only the black matching in the rooted face numbering.
    numbering = {z: j for j, z in enumerate(face)}
    return tuple(numbering[p[z]] for z in face)


def one_hub(g, order):
    # Hub h_i is i and leaf ell_i is g+i.
    sites = range(2 * g + 1)
    path = (0,) + order + (g,)
    u = cycle(sites, list(range(g + 1)))
    a = matching(sites, [(i, g + i) for i in range(1, g + 1)])
    r = matching(sites, [(j, g + k) for j, k in zip(path, path[1:])])
    face = [0] + [z for i in range(g, 0, -1) for z in (i, g + i)]
    black = list(path) + [g + i for i in path[:0:-1]]
    white = [0]
    for j in range(1, g + 1):
        if j != g:
            white.append(r[j])
        white.append(j)
    white.append(r[0])
    p_letters = {g: ()}
    t_goal = {j: () for j in range(g + 1)}
    a_goal = {0: ()}
    for j, k in zip(path, path[1:]):
        p_letters[j], p_letters[g + k] = (-k,), (k,)
        t_goal[g + k] = (-k,)
        a_goal[k] = a_goal[g + k] = a_goal[j] + (-k,)
    return check(sites, u, a, r, p_letters, face, black, white, t_goal, a_goal)


def two_hubs(g, order):
    # The x_i and y_i sites are i and g+i.
    sites = range(2 * g + 1)
    u = cycle(sites, list(range(g + 1)))
    a = cycle(sites, [0] + [g + j for j in order])
    r = matching(sites, [(i, g + i) for i in range(1, g + 1)])
    face = [0] + [g + j for j in order] + list(range(g, 0, -1))
    black = [0] + [z for j in reversed(order) for z in (g + j, j)]
    white = [0] + [z for j in range(1, g + 1) for z in (g + j, j)]
    p_letters = {0: ()}
    t_goal, a_goal = {0: ()}, {0: ()}
    for i in range(1, g + 1):
        p_letters[i], p_letters[g + i] = (i,), (-i,)
        t_goal[i], t_goal[g + i] = (), (i,)
        a_goal[i], a_goal[g + i] = (-i,), ()
        for site in (i, g + i):
            assert multiply(t_goal[site], invert_word(a_goal[site])) == (i,)
    return check(sites, u, a, r, p_letters, face, black, white, t_goal, a_goal)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--max-genus", type=int, default=6)
    args = parser.parse_args()
    if args.max_genus < 1:
        parser.error("max genus must be positive")
    for g in range(1, args.max_genus + 1):
        first = {one_hub(g, order) for order in permutations(range(1, g))}
        second = {two_hubs(g, order) for order in permutations(range(1, g + 1))}
        assert len(first) == factorial(g - 1)
        assert len(second) == factorial(g)
        print(f"g={g}  one hub={len(first)}  two hubs={len(second)}")


if __name__ == "__main__":
    main()
