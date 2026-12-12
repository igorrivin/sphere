"""Seed a registered class, and supply the marked ideal-write and shore-switch operations."""

from ast import literal_eval
from itertools import pairwise

from verify_independent_book_page_cuts import FaceTable, R
from verify_interleaved_two_hub_reset import occurrence_split
from verify_link_source_propagation import incident_edges
from verify_paired_stations_on_one_handlebody_cusp import insert_pair, setup
from verify_transport_packet_on_rank_carrier import glue, insert_packet, mate


def tetra_roles(tri, refs):
    names = FaceTable(tri, refs).names
    return {t.index(): tuple(names[t.vertex(k).index()] for k in range(4))
            for t in tri.tetrahedra()}


def seed_class(tri, refs, q, r, target_marker_pairs, owner):
    """Use different virgin stations on a single common qr direction."""
    old_size = tri.size()
    gates = []
    for target, marker in target_marker_pairs:
        table = FaceTable(tri, refs)
        (face,) = table.lookup((q, r, target))
        i, f, _ = face
        labels = tetra_roles(tri, refs)[i]
        a, _ = insert_packet(tri, (i, f, labels), (q, r, target, marker))
        refs[marker] = a, 3
    table = FaceTable(tri, refs)
    axes = set()
    for _, marker in target_marker_pairs:
        (face,) = table.lookup((q, r, marker))
        axes.add(table.edge_id(face, q, r))
        i, f, corners = face
        gates.append((i, f, (corners[r], corners[marker], corners[q])))
    assert len(axes) == 1
    refs[owner] = occurrence_split(tri, (), refs[q], face_frames=gates)
    assert tri.size() == old_size + 4*len(target_marker_pairs)


def switch_marker(tri, refs, q, r, marker):
    """Cross-register both qrH faces with equal corner roles and coherent orientation."""
    table = FaceTable(tri, refs)
    labels = tetra_roles(tri, refs)
    ports = []
    for i, f, _ in table.lookup((q, r, marker)):
        left = i, f, labels[i]
        j, g, _ = mate(tri, left)
        right = j, g, labels[j]
        # Sort each pair by the induced orientation on its labeled face.
        order = [labels[i].index(v) for v in (q, r, marker)] + [f]
        sign = tri.tetrahedron(i).orientation() * R.Perm4(*order).sign()
        ports.append((left, right) if sign == 1 else (right, left))
    first, second = ports
    for (i, f, _), _ in ports:
        tri.tetrahedron(i).unjoin(f)
    glue(tri, first[0], second[1])
    glue(tri, first[1], second[0])
    assert tri.isValid() and tri.isOrientable()


def contract_source(tri, refs, pole, source):
    """Contract a legal single pole-source edge, updating all tracked true corners."""
    table = FaceTable(tri, refs)
    (edge,) = incident_edges(tri, table, pole, source)
    labels = tetra_roles(tri, refs)
    for tet in tri.tetrahedra():
        tet.setDescription(repr(labels[tet.index()]))
    assert tri.collapseEdge(tri.edge(edge))
    new_refs = {}
    for tet in tri.tetrahedra():
        for k, name in enumerate(literal_eval(tet.description())):
            new_refs[pole if name == source else name] = tet.index(), k
    assert set(new_refs) == set(refs) - {source}
    refs.clear()
    refs.update(new_refs)
    FaceTable(tri, refs)


def check_seed(n, chosen):
    tri, refs, sites = setup(n)
    q, r, owner = 0, 1, 1000
    pairs = [(sites[i], 100+j) for j, i in enumerate(chosen)]
    seed_class(tri, refs, q, r, pairs, owner)
    table = FaceTable(tri, refs)
    axes = incident_edges(tri, table, q, r)
    assert len(axes) == len(pairs)
    assert axes == {table.edge_id(face, q, r) for face in table.lookup((q, r, owner))}
    for end in (q, r):
        assert len(incident_edges(tri, table, end, owner)) == 1
    for target, marker in pairs:
        assert incident_edges(tri, table, owner, marker)
        assert incident_edges(tri, table, marker, target)
    assert tri.isSphere()


def check_sacrificial_source(n, chosen):
    tri, refs, sites = setup(n)
    q, r, source, owner = 0, 1, sites[0], 1000
    table = FaceTable(tri, refs)
    (axis,) = incident_edges(tri, table, q, r)
    edge = tri.edge(axis)
    frames = list(edge.embeddings())
    source_pos = next(j for j, frame in enumerate(frames)
                      if table.names[frame.simplex().vertex(frame.vertices()[2]).index()] == source)
    frames = frames[source_pos:] + frames[:source_pos]
    # The fixed incoming facet is immediately before the source in the oriented circle.
    prev = frames[-1]
    i, f = prev.simplex().index(), prev.vertices()[2]
    labels = tetra_roles(tri, refs)[i]
    face = i, f, {v: k for k, v in enumerate(labels) if k != f}
    assert set(face[2]) == {q, r, source}
    targets = [table.names[z.simplex().vertex(z.vertices()[2]).index()] for z in frames]
    wanted = {sites[j] for j in chosen}
    jobs = [(y, 100+j) for j, y in enumerate(z for z in targets if z in wanted)]
    for y, marker in jobs:
        insert_pair(tri, refs, source, y, marker, q=q, r=r, source_face=face)
    table = FaceTable(tri, refs)
    gates = []
    for _, marker in jobs:
        (i, f, corners), = table.lookup((r, source, marker))
        gates.append((i, f, (corners[r], corners[marker], corners[source])))
    refs[owner] = occurrence_split(tri, (), refs[source], face_frames=gates,
                                   require_sphere=False)
    for _, marker in jobs:
        switch_marker(tri, refs, q, r, marker)
    assert tri.isSphere()
    contract_source(tri, refs, q, source)
    assert tri.isSphere()
    table = FaceTable(tri, refs)
    all_qr = incident_edges(tri, table, q, r)
    assert len(all_qr) == len(jobs)
    assert all_qr == {table.edge_id(f, q, r) for f in table.lookup((q, r, owner))}
    for y, marker in jobs:
        assert incident_edges(tri, table, y, marker)
        assert incident_edges(tri, table, marker, owner)
    for pole in (q, r):
        assert len(incident_edges(tri, table, pole, owner)) == 1


def split_vertex_disk(tri, refs, old, new, disk_tetrahedra, boundary):
    """Split a vertex over an embedded disk in its link, preserving the exterior."""
    roles = tetra_roles(tri, refs)
    rim = list(pairwise([*boundary, boundary[0]]))
    band = [tri.newTetrahedron().index() for _ in rim]
    for j, (left, right) in enumerate(rim):
        names = {old, left, right}
        (i,) = [k for k in disk_tetrahedra if names <= set(roles[k])]
        facet = next(k for k, role in enumerate(roles[i]) if role not in names)
        near = i, facet, roles[i]
        other_i, other_f, other_roles = mate(tri, near)
        assert other_i not in disk_tetrahedra
        far = other_i, other_f, tuple(new if z == old else z for z in other_roles)
        tri.tetrahedron(i).unjoin(facet)
        band_roles = (old, new, left, right)
        glue(tri, near, (band[j], 1, band_roles))
        glue(tri, far, (band[j], 0, band_roles))
    for j, (left, right) in enumerate(rim):
        k = (j+1) % len(rim)
        glue(tri, (band[j], 2, (old, new, left, right)),
             (band[k], 3, (old, new, *rim[k])))
    refs[old] = band[0], 0
    refs[new] = band[0], 1
    FaceTable(tri, refs)


def check_singleton_transfer(n):
    tri, refs, stations = setup(n)
    q, predecessor, source = 0, 1, 2
    station = n//2
    r, neighbour, target = stations[station], stations[station-1], stations[station+1]
    marker, next_source = 100, 1001
    initial = tri.size()
    table = FaceTable(tri, refs)
    (gate,) = table.lookup((q, r, source))
    insert_pair(tri, refs, source, target, marker, q=q, r=r, source_face=gate)
    roles = tetra_roles(tri, refs)
    (first,) = [i for i, v in roles.items() if set(v) == {source, r, predecessor, neighbour}]
    (second,) = [i for i, v in roles.items() if set(v) == {source, r, neighbour, q}]
    third = tri.tetrahedron(second).adjacentTetrahedron(roles[second].index(neighbour)).index()
    assert set(roles[third]) == {source, r, q, marker}
    split_vertex_disk(tri, refs, source, next_source, (first, second, third),
                      [r, predecessor, neighbour, q, marker])
    switch_marker(tri, refs, q, r, marker)
    assert tri.isSphere()
    table = FaceTable(tri, refs)
    (old_gate,) = table.lookup((q, r, next_source))
    represented = table.edge_id(old_gate, q, r)
    missing, = [f for f in table.lookup((q, r, marker))
                if table.edge_id(f, q, r) != represented]
    support, = [f for f in table.lookup((q, marker, next_source))
                if table.edge_id(f, q, marker) == table.edge_id(missing, q, marker)]
    assert tri.move02(*table.site(support, q, marker), *table.site(missing, q, marker))
    assert tri.size() == initial + 13 and tri.isSphere()
    table = FaceTable(tri, refs)
    carrier_ids = incident_edges(tri, table, q, r)
    assert len(carrier_ids) == 2
    assert carrier_ids == {table.edge_id(f, q, r) for f in table.lookup((q, r, next_source))}
    assert len(incident_edges(tri, table, q, next_source)) == 1
    for a, b in ((predecessor, source), (source, marker), (marker, target), (source, next_source)):
        assert incident_edges(tri, table, a, b)
    for untouched in set(stations) - {r, neighbour, target}:
        assert incident_edges(tri, table, next_source, untouched)


if __name__ == "__main__":
    examples = ((7, (2,)), (9, (2, 7)), (12, (2, 4, 7)), (17, (1, 5, 8, 12, 15)))
    for n, chosen in examples:
        check_seed(n, chosen)
        check_sacrificial_source(n, chosen)
    for n in (7, 15, 31):
        check_singleton_transfer(n)
    print("Both sphere constructions preserve the indexed class and a source on every carrier.")
