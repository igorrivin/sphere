"""Check the selected cyclic sectors, recognition of pure braid words and radial return deletions."""

from itertools import combinations


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def check_phases(degree, first, second):
    selected = set(first)
    width = len(first)
    check(len(selected) == len(set(second)) == width, "repeated sector")
    counts = [len(selected & {(s + x) % degree for x in first}) for s in range(degree)]
    check(counts[0] == width and max(counts[1:]) <= 1, "first copy ambiguity")
    check(all(len(selected & {(s + x) % degree for x in second}) <= 1
              for s in range(degree)), "compensating copy survives")
    return counts


def reduced(word):
    result = []
    for letter in word:
        if result and result[-1] == -letter:
            result.pop()
        else:
            result.append(letter)
    return result


def inverse(word):
    return [-letter for letter in reversed(word)]


def pure_artin_action(strands, word, kept):
    """Read the Artin action projected onto the retained punctures of a pure braid."""
    words = [[u + 1] for u in range(strands)]
    for letter in word:
        i = abs(letter) - 1
        a, b = words[i:i + 2]
        if letter > 0:
            words[i:i + 2] = (reduced(a + b + inverse(a)), a)
        else:
            words[i:i + 2] = (b, reduced(inverse(b) + a + b))
    check(all({u: sum(1 if x == u else -1 if x == -u else 0 for x in word)
               for u in range(1, strands + 1)} ==
              {u: int(u == i + 1) for u in range(1, strands + 1)}
              for i, word in enumerate(words)), "nonpure input")
    names = {site + 1: j + 1 for j, site in enumerate(kept)}
    return [reduced([(1 if x > 0 else -1) * names[abs(x)]
                     for x in words[i] if abs(x) in names]) for i in kept]


def check_gate(degree, first, second, word):
    width = len(first)
    selected = set(first)
    for gate, phases in ((word, first), (inverse(word), second)):
        for rotation in range(degree):
            kept = [i for i, s in enumerate(phases) if (rotation+s) % degree in selected]
            action = pure_artin_action(width, gate, kept)
            if phases == first and rotation == 0:
                check(action == pure_artin_action(width, word, list(range(width))),
                      "input word lost")
            else:
                check(action == [[i+1] for i in range(len(kept))], "spurious Artin action")

    # The spiral is strictly increasing. Its selected sector-ray intersections
    # form the adjacent edges of the first path. Each selected ray carries its
    # own radial path with exactly one common root.
    marked = {(sector, i) for sector in first for i in range(width)}
    main = [(sector, i) for i, sector in enumerate(first)]
    edges = [((sector, i), (sector, i + 1)) for sector in first for i in range(width - 1)]
    changes = 0
    while edges:
        leaf = next(v for v in marked if v not in main and sum(v in e for e in edges) == 1)
        edges = [e for e in edges if leaf not in e]
        marked.remove(leaf)
        changes += 1
    check(marked == set(main) and changes == width*(width-1), "incomplete destabilization")
    return changes


def check_single_push_and_brunnian(width, borromean):
    degree = 4*(width-1)
    phases = (0, *range(3, degree, 4))
    moved = (1, *phases[1:])
    for sites, primary in ((phases, True), (moved, False)):
        for shift in range(degree):
            kept = [i for i, x in enumerate(sites) if (x+shift) % degree in phases]
            if primary and shift == 0:
                check(len(kept) == width, "single-push data gate not fully retained")
            else:
                check(0 not in kept or len(kept) == 1, "compensating moving strand visible")
    degree = width+2
    phases = tuple(range(width))
    moved = (*phases[:-1], width)
    for sites, primary in ((phases, True), (moved, False)):
        for shift in range(degree):
            kept = [i for i, x in enumerate(sites) if (x+shift) % degree in phases]
            if primary and shift == 0:
                check(len(kept) == width, "Brunnian data gate not fully retained")
            else:
                check(len(kept) < width, "surviving Brunnian compensator")
                if width == 3:
                    check(pure_artin_action(3, borromean, kept) == [[i+1] for i in range(len(kept))],
                          "Borromean projection survived")
    if width == 3:
        check(pure_artin_action(3, borromean, [0,1,2]) != [[1],[2],[3]],
              "trivial Borromean data action")


def minimum_degree_four():
    # Any witness may translate both sectors to contain zero without changing its difference tests.
    for degree in range(16, 21):
        rows = [(0, *rest) for rest in combinations(range(1, degree), 3)]
        diffs = [frozenset((a-b) % degree for a in sites for b in sites if a != b) for sites in rows]
        for i, left in enumerate(diffs):
            if len(left) == 12:
                for j, right in enumerate(diffs):
                    if left.isdisjoint(right):
                        return degree, rows[i], rows[j]
    raise AssertionError("no four-site packing")


if __name__ == "__main__":
    three = [1, 1, 2, 2, -1, -1, -2, -2]
    four = [1, 2, 1, 2, 1, 2]*6 + [-2]*8 + [3]*4
    for m, first, second, words in ((12, (0, 1, 3), (0, 4, 8), [three]),
                                    (20, (0, 1, 3, 14), (17, 1, 5, 13),
                                     [[1, 2, -1, 3, 3, 1, -2, -1], [3, 3, 2, 2, 1, 1]])):
        counts = check_phases(m, first, second)
        for word in words:
            removals = check_gate(m, first, second, word)
        print(f"{m} sheets, {len(first)} selected link components, "
              f"{removals} radial destabilizations; all compensating gates disappear")
    # The long gate has the right input-strand permutation without expanding its free group words.
    strand_order = list(range(4))
    for letter in four:
        i = abs(letter)-1
        strand_order[i], strand_order[i+1] = strand_order[i+1], strand_order[i]
    check(strand_order == list(range(4)), "nonpure clock")
    for m, inputs, outputs, winds in (
        (20, (0, 1, 3, 14), (17, 1, 5, 13), (-3, 0, 2, -1)),
        (22, (0, 3, 7, 12), (20, 4, 6, 12), (-2, 1, -1, 0)),
    ):
        check_phases(m, inputs, outputs)
        check(tuple((a+t) % m for a, t in zip(inputs, winds)) == outputs, "split windings")
        print(f"{m} sheets: {2*sum(map(abs, winds))} mixed crossing changes suffice")
    for width in range(2, 31):
        check_single_push_and_brunnian(width, three)
    print("One-point gates and Brunnian gates verified through width 30, including the five-sheet Borromean lift")
    minimum, a, b = minimum_degree_four()
    check(minimum == 20, "incorrect optimal cyclic packing")
    print(f"Minimum width-four packing degree {minimum}; first enumerated witness {a}, {b}")
