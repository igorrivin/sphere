"""Check the second bridge at the other endpoint of the close-book edge."""
from argparse import ArgumentParser
from itertools import permutations

from verify_boundary_wall_fusion_with_future_guard import split_along_link_bigon
from verify_two_pool_coned_cut_handlebody import (
    attach_primitive_handle, build, short_white_rim,
)
from verify_two_pool_native_guards import Flank, edge, endpoints, face, prepare


def verify(order, station):
    triangulation, signatures, records = build(order, compression_data=True)
    pockets, _ = prepare(triangulation, signatures)
    pocket = pockets[station]
    for tetrahedron in triangulation.tetrahedra():
        tetrahedron.setDescription(str(tetrahedron.index()))

    def flanks():
        current = {tet.description(): tet.index() for tet in triangulation.tetrahedra()}
        return tuple(Flank(current[str(old.tet)], old.label)
                     for old in (pocket.left, pocket.right))

    attach_primitive_handle(triangulation, records[station])
    left, right = flanks()
    path = short_white_rim(triangulation, left.wf, right.wf)
    assert len(path) == 5
    for expected in (4, 3):
        boundary_edge = triangulation.edge(path[1])
        assert boundary_edge.degree() == 2
        occurrence = boundary_edge.embedding(0)
        corners = occurrence.vertices()
        saved = occurrence.simplex().index(), corners[0], corners[1]
        triangulation.layerOn(boundary_edge)
        previous = edge(triangulation, saved)
        assert previous.degree() == 3 and triangulation.pachner(previous)
        left, right = flanks()
        path = short_white_rim(triangulation, left.wf, right.wf)
        assert len(path) == expected

    white = triangulation.tetrahedron(left.tet).vertex(0).index()
    pole = triangulation.tetrahedron(left.tet).vertex(2).index()
    closing = triangulation.edge(path[1])
    other, = endpoints(closing) - {white}
    second_guards = []
    other_ref = None
    for occurrence in closing.embeddings():
        tet = occurrence.simplex()
        for side in range(4):
            if tet.adjacentTetrahedron(side) is not None:
                continue
            corners = {tet.vertex(j).index(): j for j in range(4) if j != side}
            if white not in corners or other not in corners:
                continue
            assert tet.vertex(side).index() == pole
            item = tet.index(), corners[white]
            if item not in second_guards:
                second_guards.append(item)
            other_ref = tet.index(), corners[other]
    assert len(second_guards) == 2
    assert triangulation.closeBook(closing)

    def guards(refs):
        return [face(triangulation, ref).embedding(0) for ref in refs]

    white = triangulation.tetrahedron(left.tet).vertex(0).index()
    retained = split_along_link_bigon(
        triangulation, white, guards([left.pfw, right.pfw]), require_valid=False,
    )
    assert triangulation.isValid()
    occurrence = retained.embedding(0)
    corners = occurrence.vertices()
    retained_ref = occurrence.simplex().index(), corners[0], corners[1]
    other = triangulation.tetrahedron(other_ref[0]).vertex(other_ref[1]).index()
    removed = split_along_link_bigon(
        triangulation, other, guards(second_guards), require_valid=False,
    )
    assert triangulation.isValid() and triangulation.has20(edge(triangulation, retained_ref))
    assert triangulation.move20(removed)
    left, right = flanks()
    assert triangulation.isValid() and triangulation.isOrientable()
    assert triangulation.countBoundaryComponents() == 1
    assert triangulation.boundaryComponent(0).eulerChar() == 4 - 2 * len(order)
    homology = triangulation.homology()
    assert homology.rank() == len(order) - 1 and homology.countInvariantFactors() == 0
    if len(order) == 1:
        assert triangulation.isBall()

    axis = edge(triangulation, left.fp)
    assert axis == edge(triangulation, right.fp)
    bridge = edge(triangulation, retained_ref)
    assert bridge.degree() == 2
    outside, = [v for v in endpoints(bridge) if triangulation.vertex(v).isBoundary()]
    inside, = endpoints(bridge) - {outside}
    word = [em.simplex().vertex(em.vertices()[2]).index() for em in axis.embeddings()]
    markers = [triangulation.tetrahedron(flank.tet).vertex(3).index()
               for flank in (left, right)]
    assert all(word.count(m) == 1 for m in markers)
    start = word.index(markers[0])
    word = word[start:] + word[:start]
    stop = word.index(markers[1])
    intervals = [word[1:stop], word[stop + 1:]]
    short, = [seq for seq in intervals if len(seq) == 5 and seq[0] == outside
              and seq[1] == inside and seq[3] == inside and seq[4] == outside]
    assert short[2] not in (inside, outside)
    assert word.count(inside) == 2
    neighbours = set().union(*(endpoints(e) for e in triangulation.edges()
                               if inside in endpoints(e))) - {inside}
    assert len(neighbours) == 4


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--through", type=int, default=4)
    args = parser.parse_args()
    count = 0
    for genus in range(1, args.through + 1):
        for order in permutations(range(1, genus + 1)):
            for station in range(1, genus + 1):
                verify(order, station)
                count += 1
    print(f"{count} one-step double bridges verified, including both receipt positions")


if __name__ == "__main__":
    main()
