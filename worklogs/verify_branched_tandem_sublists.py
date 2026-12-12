"""Check the ordered three-port ball carrying full repeated sublists."""

from itertools import pairwise

from verify_staggered_two_lane_book import NamedBall


def chart(stations):
    end = stations + 1
    cells = []
    for i in range(end):
        for triangle in (('a', 'b', 'h'), ('a', 'c', 'h'), ('b', 'c', 'h')):
            lower = [(i, corner) for corner in triangle]
            upper = [(i + 1, corner) for corner in triangle]
            for pivot in range(3):
                cells.append(tuple(lower[:pivot + 1] + upper[pivot:]))
    prism = NamedBall(cells)
    old_side = [tuple(face) for _, _, face in prism.facets(boundary_only=True)
                if all(corner in ('b', 'c') for _, corner in face)]
    assert len(old_side) == 2 * end
    new_side = []
    for i in range(end):
        new_side.append(((0, 'c'), (i, 'b'), (i + 1, 'b')))
        new_side.append(((end, 'b'), (i, 'c'), (i + 1, 'c')))
    cells.extend((('side',), *face) for face in old_side + new_side)
    ball = NamedBall(cells)
    assert ball.tri.size() == 13 * end and ball.tri.isBall()

    rim = [(i, 'a') for i in range(end + 1)]
    rim += [(i, 'c') for i in reversed(range(end + 1))]
    rim += [(i, 'b') for i in reversed(range(end + 1))]
    rim.append(rim[0])
    boundary = [tuple(face) for _, _, face in ball.facets(boundary_only=True)]
    assert len(set(rim[:-1])) == len(rim) - 1
    for first, last in pairwise(rim):
        assert len(ball.edge_ids(first, last)) == 1
        assert any(first in face and last in face for face in boundary)
    sphere = NamedBall(cells + [(('cap',), *face) for face in boundary])
    assert sphere.tri.isValid() and sphere.tri.isClosed() and sphere.tri.isSphere()
    seen = set()
    for i in range(1, end):
        y_edges = [next(iter(sphere.edge_ids((i, 'h'), (i, entry))))
                   for entry in ('a', 'b', 'c')]
        assert len(set(y_edges)) == 3 and seen.isdisjoint(y_edges)
        seen.update(y_edges)
    print(f"{stations} ordered Y charts: {ball.tri.size()} ball and {sphere.tri.size()} sphere tetrahedra")


if __name__ == '__main__':
    for k in (1, 2, 5, 9, 17):
        chart(k)
