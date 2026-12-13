"""Decode fixed-source hexagon visits using just the marked, rooted source vertex link."""

from argparse import ArgumentParser
from itertools import permutations
from random import Random

from verify_hexagon_visit_history import polygon_stock, write_visit


CORNERS = tuple(range(4))


def inverse(p):
    return tuple(p.index(j) for j in CORNERS)


def compose(p, q):
    return tuple(p[q[j]] for j in CORNERS)


class SourceLink:
    """A 2D triangle pairing. The fourth corner label records the removed U corner."""

    def __init__(self, tri, root, tags, names):
        self.tips, self.edges, self.tags = {}, {}, {}
        for embedding in tri.tetrahedron(root).vertex(3).embeddings():
            tet, u = embedding.simplex(), embedding.vertex()
            name = names[tet.index()]
            assert name not in self.tips
            self.tips[name] = u
            self.tags[name] = tags.get(tet.index(), ('original',))
            for f in CORNERS:
                if f != u:
                    gluing = tet.adjacentGluing(f)
                    self.edges[name, f] = (names[tet.adjacentTetrahedron(f).index()],
                                           tuple(gluing[j] for j in CORNERS))

    def star(self, triangle, corner):
        """All occurrences of one vertex of the current abstract triangle pairing."""
        seen = {triangle: corner}
        pending = [triangle]
        while pending:
            here = pending.pop()
            for f in set(CORNERS) - {self.tips[here], seen[here]}:
                peer, p = self.edges[here, f]
                if peer in seen:
                    assert seen[peer] == p[seen[here]]
                else:
                    seen[peer] = p[seen[here]]
                    pending.append(peer)
        return set(seen)

    def target_circle(self, root):
        here, w, f = root, 2, 1
        result = []
        while True:
            if self.tags[here][:2] == ('printer', 0):
                result.append(here)
            here, p = self.edges[here, f]
            w = p[w]
            f, = set(CORNERS) - {self.tips[here], w, p[f]}
            if here == root:
                return result

    def cap(self, triangle):
        patch, pending = {triangle}, [triangle]
        while pending:
            here = pending.pop()
            kind, far, _ = self.tags[here]
            assert kind == 'cap'
            for f in CORNERS:
                if f == self.tips[here] or (f == 3 and not far):
                    continue
                peer, _ = self.edges[here, f]
                if peer not in patch:
                    patch.add(peer)
                    pending.append(peer)
        assert len(patch) == 8
        return patch

    def excise(self, removed, bridges):
        """Join exterior edges by the supplied identifications across deleted triangles."""
        for a, f, b, bridge in bridges:
            left, p = self.edges[a, f]
            right, q = self.edges[b, bridge[f]]
            assert left not in removed and right not in removed
            gluing = compose(q, compose(bridge, inverse(p)))
            self.edges[left, p[f]] = right, gluing
            self.edges[right, q[bridge[f]]] = left, inverse(gluing)
        for here in removed:
            for f in set(CORNERS) - {self.tips[here]}:
                del self.edges[here, f]
            del self.tips[here], self.tags[here]

    def unsplit_source(self, printers):
        strips = set()
        for here in printers:
            _, _, (_, _, w, _) = self.tags[here]
            closing, _ = self.edges[here, w]
            assert self.tags[closing][0] == 'U'
            strips.update(self.star(closing, 1))

        rings = []
        for shore in (0, 1):
            ring = {t for t in strips if self.tags[t][:2] == ('U', shore)}
            first, = [t for t in ring if self.tags[t][2] == 'closing']
            ordered = [first]
            here, _ = self.edges[first, 2]
            while here != first:
                assert here in ring and len(ordered) < len(ring)
                ordered.append(here)
                here, _ = self.edges[here, 2]
            assert set(ordered) == ring
            rings.append(ordered)
        assert len(rings[0]) == len(rings[1])
        self.excise(strips, [(a, 1, b, CORNERS) for a, b in zip(*rings)])

    def pop_visit(self, root):
        first, _ = self.edges[root, 1]
        outer = self.cap(first)
        central, = [t for t in outer if self.tags[t] == ('cap', 0, 1)]
        at_g = self.star(central, 2)
        printers = []
        for side in (0, 1):
            printer, = [t for t in at_g if self.tags[t][:2] == ('printer', side)]
            printers.append(printer)
        p0, p1 = printers
        roles0, roles1 = self.tags[p0][2], self.tags[p1][2]
        inner_start, _ = self.edges[p0, roles0[3]]
        inner = self.cap(inner_start)
        assert not outer & inner

        bases = [{self.tags[t][2]: t for t in patch if self.tags[t][1] == 0}
                 for patch in (outer, inner)]
        self.excise(outer | inner, [(bases[0][j], 3, bases[1][j], CORNERS) for j in CORNERS])
        self.unsplit_source(printers)

        closing, _ = self.edges[p0, roles0[0]]
        strips = self.star(closing, 1)
        assert len(strips) == 4 and all(self.tags[t][0] == 'W' for t in strips)
        ends = {self.tags[t][1:]: t for t in strips}
        self.excise(strips, [(ends[0, pos], 1, ends[1, pos], CORNERS)
                             for pos in ('first', 'closing')])
        matching = tuple(roles1[roles0.index(c)] for c in CORNERS)
        self.excise(set(printers), [(p0, roles0[3], p1, matching)])
        return p0


def add_marks(tri, start, target, distance_u, tags):
    """Use a fixed palette. Route lengths, target IDs, and visit numbers are never marks."""
    source, goal = tri.tetrahedron(0), tri.tetrahedron(target)
    vertices = [source.vertex(c) for c in (0, 3, 2)] + [goal.vertex(3)]
    for side in (0, 1):
        tet = tri.tetrahedron(start + side)
        roles = tuple(next(j for j in CORNERS if tet.vertex(j) == v) for v in vertices)
        tags[start + side] = ('printer', side, roles)
    next_id = start + 2
    for kind, distance in [('W', 2), ('U', distance_u)]:
        for side in (0, 1):
            for i in range(distance + 1):
                pos = 'closing' if i == distance else 'first' if i == 0 else 'middle'
                tags[next_id] = (kind, side, pos)
                next_id += 1
    for _ in (0, 1):
        for far in (0, 1):
            for panel in CORNERS:
                tags[next_id] = ('cap', far, panel)
                next_id += 1
    assert next_id == tri.size()


def verify(size, visits):
    assert all(0 < v < size for v in visits)
    tri = polygon_stock(size)
    tags, targets = {}, {}
    for station in visits:
        start = tri.size()
        _, distance_u = write_visit(tri, size, station)
        add_marks(tri, start, station, distance_u, tags)
        targets[start] = station

    # Forget all chronological tetrahedron indices. Only the oracle below knows 'targets'.
    names = list(range(tri.size()))
    Random(2026).shuffle(names)
    root = names[0]
    link = SourceLink(tri, 0, tags, names)
    oracle = {names[k]: v for k, v in targets.items()}
    circle = [oracle[k] for k in link.target_circle(root)]
    if circle:
        assert sorted(circle) == sorted(visits)
        consecutive = list(zip(circle, circle[1:] + circle[:1]))
        assert min(sum(a < b for a, b in consecutive), sum(a > b for a, b in consecutive)) <= 1
    assert [oracle[link.pop_visit(root)] for _ in visits] == list(reversed(visits))
    original = SourceLink(polygon_stock(size), 0, {}, names)
    assert link.edges == original.edges and link.tips == original.tips and link.tags == original.tags
    return tri.size()


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--size', type=int, default=9)
    parser.add_argument('--samples', type=int, default=3)
    parser.add_argument('--exhaustive', action='store_true')
    args = parser.parse_args()
    targets = list(range(1, args.size))
    if args.exhaustive:
        programs = permutations(targets)
    else:
        programs = [targets, targets[::-1], targets[::2]]
        programs += [Random(i).sample(targets, len(targets)) for i in range(args.samples)]
        repeated = Random(args.size).choices(targets, k=2 * args.size)
        programs.append(repeated)
    count = 0
    for program in programs:
        verify(args.size, program)
        count += 1
    print(f'{count} programs decoded from randomly renumbered source links at polygon size {args.size}.')
