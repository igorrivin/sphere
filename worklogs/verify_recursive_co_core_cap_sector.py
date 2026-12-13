"""Check the cyclic orders and the parent tree after capping the selected co-cores."""
from argparse import ArgumentParser
from itertools import product
from math import factorial


def cycles(perm):
    pending = set(perm)
    result = []
    while pending:
        x = min(pending)
        group = []
        while x in pending:
            pending.remove(x)
            group.append(x)
            x = perm[x]
        assert x == group[0]
        result.append(group)
    return result


def check(parents):
    g = len(parents)
    odd = [("odd", kind, j) for j in range(1, g + 1) for kind in "ab"]
    even = []
    for gap in range(g, -1, -1):
        even.extend(("even", "b", j) for j, p in enumerate(parents, 1) if p == gap)
        if gap:
            even.append(("even", "a", gap))
    word = odd + even
    mate = {s: ("even" if s[0] == "odd" else "odd", *s[1:]) for s in word}
    # The graph rotation and pairing have one face, whose dart order is word.
    rotation = {s: mate[word[i-1]] for i, s in enumerate(word)}
    old_vertices = cycles(rotation)
    assert len(old_vertices) == 1
    vertex = [s for s in old_vertices[0] if s[1] == "b"]
    # Delete the a-edges from the cyclic order at the single vertex.
    capped_rotation = {s: vertex[(i+1) % len(vertex)] for i, s in enumerate(vertex)}
    faces = cycles({s: mate[capped_rotation[s]] for s in vertex})
    assert len(faces) == g + 1
    labels = {}
    for face in faces:
        children = [j for side, kind, j in face if side == "odd"]
        assert len(children) <= 1
        place = children[0] if children else 0
        for s in face:
            labels[s] = place
    assert {labels[("odd", "b", j)] for j in range(1, g + 1)} == set(range(1, g+1))
    assert [labels[("even", "b", j)] for j in range(1, g+1)] == list(parents)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--through", type=int, default=7)
    args = parser.parse_args()
    for g in range(1, args.through+1):
        count = 0
        for parents in product(*(range(j) for j in range(1, g+1))):
            check(parents)
            count += 1
        assert count == factorial(g)
        print(f"{g} cuts, {count} face tables")
