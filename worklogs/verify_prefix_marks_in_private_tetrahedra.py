"""Read a variable-length word inside a single tetrahedron from its boundary."""

from itertools import combinations, product
from random import Random

from verify_staggered_two_lane_book import NamedBall


def inserted(corners, index, apex):
    return (*corners[:index], apex, *corners[index + 1:])


def word_ball(digits):
    corners = tuple(range(4))
    cells = {corners}
    for offset in range(len(digits) + 1):
        cells.remove(corners)
        children = [inserted(corners, i, 4 + offset) for i in range(4)]
        cells.update(children)
        if offset < len(digits):
            corners = children[digits[offset]]
    return NamedBall(sorted(cells))


def read(native, boundary):
    neighbours = {v.index(): set() for v in native.vertices()}
    for edge in native.edges():
        a, b = (edge.vertex(i).index() for i in range(2))
        neighbours[a].add(b)
        neighbours[b].add(a)
    rest = set(neighbours).difference(boundary)
    corners = boundary
    digits = []
    while rest:
        apex, = rest.intersection(*(neighbours[v] for v in corners))
        rest.remove(apex)
        if rest:
            options = [inserted(corners, i, apex) for i in range(4)]
            i, = (i for i, vs in enumerate(options) if rest.intersection(*(neighbours[v] for v in vs)))
            digits.append(i)
            corners = options[i]
    return tuple(digits)


def verify(digits, close=False):
    ball = word_ball(digits)
    assert ball.tri.size() == 1 + 3 * (len(digits) + 1)
    ids = dict(ball.corners())
    assert ball.tri.isBall() and read(ball.tri, tuple(ids[i] for i in range(4))) == digits
    if close:
        exterior = [(1000, *face) for face in combinations(range(4), 3)]
        sphere = NamedBall(ball.cells + exterior)
        assert sphere.tri.isSphere()
        return sphere.tri.size()


if __name__ == '__main__':
    for length in range(5):
        for digits in product(range(4), repeat=length):
            verify(digits)
    rng = Random(144)
    size = verify(tuple(rng.randrange(4) for _ in range(81)), close=True)
    print(f'341 fully decoded relative balls and a closed {size}-tetrahedron sphere.')
