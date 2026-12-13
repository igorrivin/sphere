"""Verify an actual relative 2-handle comparing two old crossing sites."""
from argparse import ArgumentParser
from itertools import combinations, permutations

from verify_two_pool_coned_cut_handlebody import attach_polygon_handle, build


def attach_comparison(t, left, right):
    first_faces, first, _ = left
    second_faces, second, _ = right
    sites = {key: first[key] for key in ("B", "F", "P")}
    sites.update(I=first["M"], J=second["M"], C=first["C"], D=second["C"])
    corners = [("B", "F", "I"), ("B", "F", "J")]
    return attach_polygon_handle(t, first_faces[1:] + second_faces[1:], sites, corners)


def reduced_chain(chain, basis):
    """Return the normal form of a mod-two edge chain for this ordered echelon basis."""
    for pivot in sorted(basis, reverse=True):
        if chain & (1 << pivot):
            chain ^= basis[pivot]
    return chain


def verify_spot_classes(t, spot_edges, left, right):
    boundaries = {}
    for triangle in t.triangles():
        chain = 0
        for corner in range(3):
            chain ^= 1 << triangle.edge(corner).index()
        remainder = reduced_chain(chain, boundaries)
        if remainder:
            boundaries[remainder.bit_length() - 1] = remainder

    independent = {}
    classes = {}
    for site, edges in spot_edges.items():
        a, b = edges
        classes[site] = reduced_chain((1 << a) ^ (1 << b), boundaries)
        if site == right:
            continue
        vector = reduced_chain(classes[site], independent)
        assert vector, (site, "dependent spot class")
        independent[vector.bit_length() - 1] = vector
    assert classes[left] == classes[right]


def check(order, i, j):
    t, _, records = build(order, compression_data=True)

    def vertex(ref):
        return t.tetrahedron(ref[0]).vertex(ref[1]).index()

    def core_edges(site):
        endpoints = {vertex(records[site][1][name]) for name in ("P", "C")}
        return {e.index() for e in t.edges()
                if {e.vertex(k).index() for k in (0, 1)} == endpoints}

    midpoint_refs = {}
    for site, record in records.items():
        cell, opposite = record[2]["Y"]
        excluded = {vertex(record[1][name]) for name in ("F", "P")}
        tet = t.tetrahedron(cell)
        midpoint, = (v for v in range(4)
                     if v != opposite and tet.vertex(v).index() not in excluded)
        midpoint_refs[site] = (cell, midpoint)
    assert all(len(core_edges(site)) == 2 for site in records)
    initial = t.size()
    caps = attach_comparison(t, records[i], records[j])
    assert t.size() == initial + 18 and len(caps) == 4
    assert t.isValid() and t.isOrientable() and t.countBoundaryComponents() == 1
    assert t.boundaryComponent(0).eulerChar() == 4 - 2 * len(order)
    assert t.homology().rank() == len(order) - 1
    assert t.homology().countInvariantFactors() == 0
    surviving_edges = {site: core_edges(site) for site in records}
    assert all(len(edges) == 2 for edges in surviving_edges.values())
    verify_spot_classes(t, surviving_edges, i, j)

    for site, record in records.items():
        source, facet = record[2]["Y"]
        source_face = t.tetrahedron(source).triangle(facet)
        crop = {source_face.vertex(k).index() for k in range(3)}
        # Its non-pole, non-front corner lies on the old meridian disk rim.
        centre = vertex(record[1]["C"])
        pole = vertex(record[1]["P"])
        midpoint = vertex(midpoint_refs[site])
        assert {pole, midpoint} <= crop
        assert any({e.vertex(k).index() for k in range(2)} == {centre, midpoint}
                   for e in t.edges())


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--through", type=int, default=4)
    args = parser.parse_args()
    cases = 0
    for genus in range(2, args.through + 1):
        for order in permutations(range(1, genus + 1)):
            for i, j in combinations(range(1, genus + 1), 2):
                check(order, i, j)
                cases += 1
    print(f"{cases} relative two-site prism gluings verified")


if __name__ == "__main__":
    main()
