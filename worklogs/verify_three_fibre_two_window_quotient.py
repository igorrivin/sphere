"""Certify the fixed secondary link exterior and its meridians using elementary Tietze moves."""

from collections import Counter

from verify_parallel_lane_sphere_clocks import cycles


def invert(word):
    return tuple(-x for x in reversed(word))


def reduce(word):
    answer = []
    for x in word:
        if answer and answer[-1] == -x:
            answer.pop()
        else:
            answer.append(x)
    return tuple(answer)


def cyclic(word):
    word = reduce(word)
    while word and word[0] == -word[-1]:
        word = word[1:-1]
    if not word:
        return ()
    return min(rotations(word))


def rotations(word):
    for direction in (word, invert(word)):
        for i in range(len(word)):
            yield direction[i:]+direction[:i]


def fixed_cover():
    # States in the 45-sheet quotient, with universal coarse action in F(P,Q).
    # Words for coarse actions are in traversal order: P,Q,T=1.
    arrows = {}
    def edge(g, v, w, coarse):
        arrows[g, v] = w, coarse
        arrows[-g, w] = v, invert(coarse)
    for i in range(15):
        j = (i+1) % 15
        wrap = (-2, -1) if j == 0 else ()
        row = (1,) if i < 3 else ((2,) if 6 <= i < 9 else ())
        for bank in range(3):
            edge(4, 15*bank+i, 15*bank+j, wrap)
        edge(1, i, 15+i, ())
        edge(1, 15+i, i, ())
        edge(1, 30+i, 30+i, ())
        edge(2, i, 30+j, row+wrap)
        edge(2, 30+j, i, invert(row+wrap))
        edge(2, 15+i, 15+i, ())
        edge(3, i, 30+i, ())
        edge(3, 30+i, j, wrap)
        edge(3, 15+i, 15+i, ())
    return arrows


def exterior_presentation():
    arrows = fixed_cover()
    roots = list(range(45))
    def root(i):
        while roots[i] != i:
            i = roots[i]
        return i
    count = 0
    generator = {}
    for g in range(1, 5):
        for i in range(45):
            j, _ = arrows[g, i]
            a, b = root(i), root(j)
            if a == b:
                count += 1
                label = count
            else:
                roots[a] = b
                label = 0
            generator[g, i] = label
            generator[-g, j] = -label
    assert count == 136

    def trace(word, state):
        upstairs, coarse = [], []
        for letter in reversed(word):
            label = generator[letter, state]
            if label:
                upstairs.append(label)
            state, path = arrows[letter, state]
            coarse.extend(path)
        return state, reduce(upstairs), reduce(coarse)

    relations = []
    for word in ((4, 1, -4, -1), (4, 3, -4, -3)):
        for state in range(45):
            end, actual, coarse = trace(word, state)
            assert end == state and not coarse
            relations.append(actual)
    rim = (1, 2, 3)
    meridians = ((1,), (2,), (3,), (4, 2, -4, -2), (4,)+rim+rim)
    marked = []
    counts = Counter()
    for i, word in enumerate(meridians):
        perm = tuple(trace(word, j)[0] for j in range(45))
        for orbit in cycles(perm):
            end, actual, coarse = trace(word*len(orbit), orbit[0])
            assert end == orbit[0]
            if not coarse:
                relations.append(actual)
                continue
            assert cyclic(coarse) in {cyclic((1,)), cyclic((2,)), cyclic((-2, -1))}
            counts[i] += 1
            marked.append(actual)
    assert counts == {2: 1, 3: 8, 4: 14}
    return relations, marked


def substitute(word, generator, image):
    images = {generator: image, -generator: invert(image)}
    return reduce(y for x in word for y in images.get(x, (x,)))


def simplify(relations, marked):
    relations = {cyclic(w) for w in relations} - {()}
    moves = Counter()
    while True:
        eliminations = [(len(w), g, w) for w in relations
                        for g, cnt in Counter(map(abs, w)).items() if cnt == 1]
        if eliminations:
            _, g, w = min(eliminations)
            i = next(i for i, v in enumerate(w) if abs(v) == g)
            image = w[i+1:]+w[:i]
            if w[i] > 0:
                image = invert(image)
            relations.remove(w)
            relations = {cyclic(substitute(v, g, image)) for v in relations} - {()}
            marked = [substitute(v, g, image) for v in marked]
            moves["eliminate"] += 1
            continue

        # Multiplying one relator by a conjugate of another is reversible.
        shortened = []
        for w in relations:
            for v in relations-{w}:
                for a in rotations(w):
                    for b in rotations(v):
                        new = cyclic(a+b)
                        if len(new) < len(w):
                            shortened.append((len(new)-len(w), new, w))
        if shortened:
            _, new, w = min(shortened)
            relations.remove(w)
            if new:
                relations.add(new)
            moves["relator product"] += 1
            continue

        if moves["Nielsen"] == 0:
            # The single free-basis change 136 -> 136 * 91.
            relations = {cyclic(substitute(w, 136, (136, 91))) for w in relations} - {()}
            marked = [substitute(w, 136, (136, 91)) for w in marked]
            moves["Nielsen"] += 1
            continue
        break
    assert moves == {"eliminate": 133, "relator product": 8, "Nielsen": 1}
    assert relations == {cyclic((136, 124, -136, -124)), cyclic((136, 130, -136, -130))}
    vectors = {tuple(w.count(g)-w.count(-g) for g in (124, 130, 136)) for w in marked}
    vectors |= {tuple(-x for x in v) for v in vectors}
    expected = {(1, 0, 0), (0, 1, 0), (1, 1, -9)}
    assert vectors == expected | {tuple(-x for x in v) for v in expected}
    print(f"F2 x Z; 23 meridian lifts in three unoriented classes {sorted(expected)}; "
          f"{dict(moves)}")


if __name__ == "__main__":
    simplify(*exterior_presentation())
