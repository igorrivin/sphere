"""Recognise the rooted numerical chain and inspect its two exposed prescribed ports."""
from verify_two_pool_coned_cut_handlebody import R


def check(stations):
    t = R.Triangulation3()
    # Both chamber lists use P,W,F,Q. Q is the cone vertex of this small half-ball.
    first = previous = None
    for _ in range(stations):
        left, right = t.newTetrahedron(), t.newTetrahedron()
        for side in (1, 2):
            left.join(side, right, R.Perm4())
        if previous is not None:
            previous.join(3, left, R.Perm4())
        else:
            first = left
        previous = right
    assert t.isValid() and t.isBall()
    assert first.triangle(3).isBoundary() and previous.triangle(3).isBoundary()
    for side in (1, 2):
        assert first.edge(0, side) == previous.edge(0, side)
    assert first.edge(1, 2) != previous.edge(1, 2)

    # Native root corner convention B,W,F,P.
    pos, neg = t.newTetrahedron(), t.newTetrahedron()
    to_numerical = R.Perm4(3, 1, 2, 0)
    pos.join(0, first, to_numerical)
    neg.join(2, pos, R.Perm4())
    neg.join(0, previous, to_numerical)
    assert t.isValid() and t.isBall() and t.size() == 2*stations + 2
    a, b = pos.triangle(1), neg.triangle(1)
    assert a.isBoundary() and b.isBoundary() and a != b
    assert pos.edge(3, 0) == neg.edge(3, 0) and pos.edge(3, 2) == neg.edge(3, 2)
    assert pos.edge(0, 2) != neg.edge(0, 2)
    assert len({pos.vertex(k).index() for k in (0, 2, 3)}) == 3


if __name__ == "__main__":
    for n in range(1, 10):
        check(n)
    print("The numerical chain and two root tetrahedra give a two-port ball for ranks 1 through 9.")
