"""Recognise the exteriors of both auxiliary theta graphs in two closed block switches."""

from verify_direct_exterior_permutation_tags import R, between, read
from verify_two_end_block_switches import switched_blocks


def theta_exterior(tri, end, hub, genus, coords, tags, permutation):
    theta = sorted(between(tri, end, hub), key=lambda edge: -edge.degree())
    assert len(theta) == genus + 1 and all(edge.degree() == 1 for edge in theta[1:])
    flags = [(edge.front().simplex().index(), edge.front().face()) for edge in theta]
    exterior = R.Triangulation3(tri)
    for j, (index, local) in enumerate(flags):
        edge = exterior.tetrahedron(index).edge(local)
        # The guard joins two distinct ordinary vertices. Each remaining edge
        # is then a loop at their common vertex, disjoint from the other loop interiors.
        assert (edge.vertex(0) == edge.vertex(1)) == (j > 0)
        exterior.pinchEdge(edge)
        assert exterior.isConnected() and exterior.isOrientable() and exterior.isValid()
        ideals = [v for v in exterior.vertices() if v.isIdeal()]
        assert [v.linkEulerChar() for v in ideals] == ([2 - 2*j] if j else [])
        read(exterior, coords, tags, permutation)

    reduced = R.Triangulation3(exterior)
    reduced.simplify()
    assert reduced.recogniseHandlebody() == genus
    return reduced.size()


def verify(block_order):
    tri, coords, tags, permutation, copies, hubs = switched_blocks(block_order)
    genus = len(block_order)
    assert tri.isClosed() and tri.isOrientable() and tri.isConnected()
    reduced = R.Triangulation3(tri)
    reduced.simplify()
    group = reduced.group()
    assert group.countGenerators() == genus and group.countRelations() == 0
    results = []
    for hub in hubs:
        end = max(copies, key=lambda q: len(between(tri, q, hub)))
        results.append(theta_exterior(tri, end, hub, genus, coords, tags, permutation))
    print(f'{len(permutation)} letters, closed group free of rank {genus}; '
          f'both theta exteriors are genus-{genus} handlebodies '
          f'({results[0]} and {results[1]} tetrahedra after simplification).')


if __name__ == '__main__':
    verify([0, 1, 2])
    verify([0, 1, 3, 4, 2])
