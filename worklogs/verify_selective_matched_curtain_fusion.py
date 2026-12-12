"""Cross native equal-depth pages and compare both balls with independently built bank trees."""

from itertools import pairwise

from verify_renewable_outer_pole_disk import mate
from verify_staggered_two_lane_book import NamedBall, R, join
from verify_two_ended_socket_curtain import face


def glue(tri, one, two):
    i, f, names = one
    j, g, roles = two
    join((tri.tetrahedron(i), names, f), (tri.tetrahedron(j), roles, g))


class Assembly:
    def __init__(self):
        self.tri = R.Triangulation3()

    def block(self, cells):
        ball = NamedBall(cells)
        offset = self.tri.size()
        self.tri.insertTriangulation(ball.tri)

        def ref(*names):
            i, f, roles = face(ball, names)
            return i + offset, f, roles
        return ref

    def build(self, tree, path=(), left=0, outer="root", lookup=None):
        if lookup is None:
            lookup = {}
        if isinstance(tree, int):
            right = left + tree
            core = self.block([(p, "C", x, y) for p in ("A", "V")
                               for x, y in pairwise(range(left, right + 1))])
            tips = []
            for w in (left, right):
                cap = self.block([("A", "C", outer, w)])
                glue(self.tri, core("A", "C", w), cap("A", "C", w))
                tips.append((cap, w))
            glue(self.tri, tips[0][0]("A", "C", outer), tips[1][0]("A", "C", outer))
            ends = [[cap("A", outer, w), cap("C", outer, w), core("C", "V", w)]
                    for cap, w in tips]
            lookup[path] = (left, outer, tips[0][0]("A", "C", outer), core)
            return ends, right

        inner = ("inner", *path)
        end = left
        strips = []
        for i, child in enumerate(tree):
            ends, end = self.build(child, path + (i,), end, inner, lookup)
            if strips:
                for one, two in zip(strips[-1][1], ends[0]):
                    glue(self.tri, one, two)
            strips.append(ends)
        caps = []
        for w, old in [(left, strips[0][0]), (end, strips[-1][1])]:
            cap = self.block([(p, inner, outer, w) for p in ("A", "C")])
            for p, lower in zip(("A", "C"), old):
                glue(self.tri, lower, cap(p, inner, w))
            caps.append((cap, w, old[2]))
        layer = []
        for p in ("A", "C"):
            lower = caps[0][0](p, inner, outer)
            layer.append(lower)
            glue(self.tri, lower, caps[1][0](p, inner, outer))
        lookup[path] = layer
        return [[cap("A", outer, w), cap("C", outer, w), last] for cap, w, last in caps], end

    def open(self, tree, address, rank):
        lookup = {}
        ends, _ = self.build(tree, lookup=lookup)
        left, middle, curtain, core = lookup[address]
        w = left + rank
        page = [curtain, core("A", "C", w), core("C", "V", w)]
        for depth in range(len(address) - 1, -1, -1):
            page.extend(lookup[address[:depth]])
        copies = [(ref, mate(self.tri, ref)) for ref in page]
        for ref in page:
            self.tri.tetrahedron(ref[0]).unjoin(ref[1])
        shores = []
        for outer in ends:
            component = self.tri.tetrahedron(outer[0][0]).component().index()
            own = [next(f for f in pair if self.tri.tetrahedron(f[0]).component().index() == component)
                   for pair in copies]
            cap = self.block([("A", "C", middle, w)])
            for ref, names in zip(own, [("A", "C", middle), ("A", "C", w)]):
                glue(self.tri, ref, cap(*names))
            end = [cap("A", middle, w), cap("C", middle, w), *own[2:]]
            shores.append([(i, f, tuple("tip" if v == w else v for v in roles))
                           for i, f, roles in end])
        return shores, ends[0][0]


def read_group(tet, a, g, station, depth):
    """Only local corner roles and depth are available to this inverse."""
    hidden, = set(range(4)) - {a, g, station}
    forward = tet.adjacentGluing(station)
    far = tet.adjacentTetrahedron(station)
    end = far.vertex(forward[station])
    if depth == 0:
        data = tet.edge(a, hidden).degree() - 2
    else:
        inside = tet.adjacentGluing(g)
        first = (tet.adjacentTetrahedron(g), inside[a], inside[hidden], inside[station])
        data = []
        while True:
            child, child_end, last = read_group(*first, depth - 1)
            data.append(child)
            if child_end == end:
                break
            child_far, ca, cg, cr, missing = last
            perm = child_far.adjacentGluing(missing)
            first = (child_far.adjacentTetrahedron(missing), perm[ca], perm[cg], perm[cr])
    return data, end, (far, forward[a], forward[g], forward[station], forward[hidden])


def read_root(tri, ref, depth):
    i, _, roles = ref
    return read_group(tri.tetrahedron(i), roles.index("A"), roles.index("root"),
                      roles.index(0), depth)[0]


def mixed(one, two, path, first_length, second_length):
    k, *tail = path
    if tail:
        middle = [mixed(one[k], two[k], tail, first_length, second_length)]
    else:
        middle = [first_length, two[k] - second_length]
    return [*one[:k], *middle, *two[k + 1:]]


def expected(tree):
    fresh = Assembly()
    fresh.build(tree)
    assert fresh.tri.isValid() and fresh.tri.isBall()
    return fresh.tri.isoSig()


def stock_size(tree):
    if isinstance(tree, int):
        return 2 * tree + 2
    return 4 + sum(stock_size(child) for child in tree)


def trial(one, two, path, x, y):
    native = Assembly()
    a, left_a = native.open(one, path, x)
    b, left_b = native.open(two, path, y)
    assert native.tri.isValid() and native.tri.countComponents() == 4
    for prefix, suffix in [(a[0], b[1]), (b[0], a[1])]:
        for first, second in zip(prefix, suffix):
            glue(native.tri, first, second)
    assert native.tri.size() == stock_size(one) + stock_size(two) + 4
    assert native.tri.isValid() and native.tri.countComponents() == 2
    actual = native.tri.triangulateComponents()
    assert all(ball.isBall() for ball in actual)
    predicted = [mixed(one, two, path, x, y), mixed(two, one, path, y, x)]
    assert [read_root(native.tri, r, len(path)) for r in (left_a, left_b)] == predicted
    assert sorted(ball.isoSig() for ball in actual) == sorted(expected(tree) for tree in predicted)


if __name__ == "__main__":
    a = [[3, 4, 5], [4, 6, 5], [3, 3, 7]]
    b = [[6, 3, 3], [7, 4, 3], [5, 3, 6]]
    for i in range(3):
        for j in range(3):
            trial(a, b, (i, j), 1, 2)
    # Depth three, including pre-existing excesses outside the target on either shore.
    one = [a[:2], [[2, 3, 2, 4], [5, 4, 6]]]
    two = [[[2, 4, 3, 5], [4, 6, 3]], b[:2]]
    for i, j, k in [(0, 1, 1), (1, 1, 0), (1, 1, 2)]:
        trial(one, two, (i, j, k), 2, 1)
    print("12 matched native transfers, including existing excess groups: all 24 ball signatures agree.")
