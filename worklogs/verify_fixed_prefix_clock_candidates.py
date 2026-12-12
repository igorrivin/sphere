"""Check the one-meeting lemma and a noisy inverse for a bounded-gap clock."""

from itertools import product


def eligible(left, right, width):
    return [(left[r], right[r]) for r in range(1, width + 1)]


def forward(ranks, width):
    # The same negative nametag on the two sides denotes two unrelated blanks.
    left = list(range(-width - 1, 0))
    right = left.copy()
    meetings = set()
    for born, rank in enumerate(ranks):
        right.append(right.pop(0))
        left.insert(rank, born)
        right.insert(rank, born)
        candidates = set(eligible(left, right, width))
        assert meetings.isdisjoint(candidates)
        meetings.update(candidates)
        assert (born, born) in candidates
    return left, right


def reverse(left, right, width, ranks, directed_pairs, selected):
    left, right = left.copy(), right.copy()
    code = []
    histogram = []
    for t in reversed(range(len(ranks))):
        candidates = eligible(left, right, width)
        options = [r for r, pair in enumerate(candidates, 1) if pair in directed_pairs]
        if t in selected:
            code.append(options.index(ranks[t]))
            histogram.append(len(options))
        else:
            code.append(ranks[t])
        rank = options[code[-1]] if t in selected else code[-1]
        assert left.pop(rank) == right.pop(rank) == t
        right.insert(0, right.pop())
    assert sum(histogram) <= len(directed_pairs)
    return code


def decode(unlabelled_relation, size, width, steps, selected, code):
    left, right = list(range(size)), list(range(size))
    recovered = []
    for t, field in zip(reversed(range(steps)), code):
        if t in selected:
            options = [
                r for r in range(1, width + 1) if (left[r], right[r]) in unlabelled_relation
            ]
            rank = options[field]
        else:
            rank = field
        recovered.append(rank)
        left.pop(rank)
        right.pop(rank)
        right.insert(0, right.pop())
    return tuple(reversed(recovered))


def verify(width, steps):
    terminal_matchings = set()
    selected = set(range(steps)) - set(range(2, steps, 3))
    noisy_pairs = {(i, j) for i in selected for j in selected if i // 3 == j // 3}
    true_pairs = {(i, i) for i in range(steps)}
    for ranks in product(range(1, width + 1), repeat=steps):
        left, right = forward(ranks, width)
        positions_l = {tag: r for r, tag in enumerate(left)}
        positions_r = {tag: r for r, tag in enumerate(right)}
        for pairs, mask in ((true_pairs, set(range(steps))), (noisy_pairs, selected)):
            relation = frozenset((positions_l[i], positions_r[j]) for i, j in pairs)
            code = reverse(left, right, width, ranks, pairs, mask)
            assert decode(relation, len(left), width, steps, mask, code) == ranks
            if pairs == true_pairs:
                assert not any(code)
                terminal_matchings.add(relation)
    assert len(terminal_matchings) == width**steps
    print(f"width {width}, {steps} rounds, {len(terminal_matchings)} distinct exact matchings")


if __name__ == "__main__":
    for width, steps in ((1, 15), (2, 9), (3, 7), (4, 6)):
        verify(width, steps)
