"""Fill the torus cusp along an opposite three-edge slope and preserve the write."""

from itertools import product

from verify_independent_book_page_cuts import FaceTable, R
from verify_link_source_propagation import incident_edges
from verify_paired_stations_on_one_handlebody_cusp import setup
from verify_shared_class_carrier import switch_marker, tetra_roles
from verify_transport_packet_on_rank_carrier import glue, mate


def subdivide_unique_edge(tri, refs, a, b, tip):
    """Stellar subdivision with labeled exterior face pairings, including parallel faces."""
    table = FaceTable(tri, refs)
    (edge,) = incident_edges(tri, table, a, b)
    degree = tri.edge(edge).degree()
    result = R.Triangulation3()
    shores, new_refs = {}, {}
    for i, old in tetra_roles(tri, refs).items():
        split = a in old and b in old
        cells = [tuple(tip if v == endpoint else v for v in old)
                 for endpoint in (a, b)] if split else [old]
        tetra = [(result.newTetrahedron().index(), row) for row in cells]
        for j, row in tetra:
            for k, v in enumerate(row):
                new_refs[v] = j, k
        if split:
            (left, lroles), (right, rroles) = tetra
            glue(result, (left, lroles.index(b), lroles), (right, rroles.index(a), rroles))
        for f, opposite in enumerate(old):
            support = set(old) - {opposite}
            if {a, b} <= support:
                support.add(tip)
            pieces = {}
            for j, row in tetra:
                for k, role in enumerate(row):
                    face = frozenset(row) - {role}
                    if face <= support:
                        pieces[face] = j, k, row
            shores[i, f] = pieces
    for (i, f), here in shores.items():
        t = tri.tetrahedron(i)
        there = t.adjacentTetrahedron(f).index(), t.adjacentGluing(f)[f]
        if (i, f) < there:
            assert here.keys() == shores[there].keys()
            for key in here:
                glue(result, here[key], shores[there][key])
    assert result.isSphere() and result.size() == tri.size() + degree
    return result, new_refs


def triangle_cap(tri, refs, apex, vertices, faces):
    """Compress the link of apex along the oriented simple triangle of material faces."""
    labels = tetra_roles(tri, refs)
    table = FaceTable(tri, refs)
    ports = []
    for k, (i, f, corners) in enumerate(faces):
        a, b = vertices[k-2], vertices[k-1]
        assert {apex, a, b} == corners.keys()
        assert table.edge_id(faces[k], apex, b) == table.edge_id(faces[(k+1) % 3], apex, b)
        near = i, f, labels[i]
        j, g, _ = mate(tri, near)
        far = j, g, labels[j]
        signed = R.Perm4(corners[apex], corners[a], corners[b], f).sign()
        ports.append((near, far) if tri.tetrahedron(i).orientation()*signed == 1 else (far, near))
    for (i, f, _), _ in ports:
        tri.tetrahedron(i).unjoin(f)
    cap = [tri.newTetrahedron().index() for _ in range(2)]
    roles = (apex, *vertices)
    glue(tri, (cap[0], 0, roles), (cap[1], 0, roles))
    for k, pair in enumerate(ports, 1):
        for number, side in zip(cap, pair):
            glue(tri, (number, k, roles), side)


def gates(tri, refs, q, r, p, w, y):
    """Input selector on the live and opposite carriers."""
    table = FaceTable(tri, refs)
    (target,) = table.lookup((q, r, y))
    for source, left, right in product(table.lookup((q, r, w)), table.lookup((r, p, w)),
                                       table.lookup((r, p, y))):
        if (table.edge_id(source, q, r) == table.edge_id(target, q, r)
                and table.edge_id(source, r, w) == table.edge_id(left, r, w)
                and table.edge_id(left, r, p) == table.edge_id(right, r, p)
                and table.edge_id(right, r, y) == table.edge_id(target, r, y)):
            return source, target
    return None


def opposite_write(tri, refs, q, r, p, w, y, tip):
    selected = gates(tri, refs, q, r, p, w, y)
    if selected is None:
        return None
    before = tri.size()
    table = FaceTable(tri, refs)
    source, target = selected
    assert tri.move02(*table.site(source, q, r), *table.site(target, q, r))
    result, new_refs = subdivide_unique_edge(tri, refs, q, y, tip)
    switch_marker(result, new_refs, q, r, tip)
    assert result.countBoundaryComponents() == 1 and result.recogniseHandlebody() == 1
    table = FaceTable(result, new_refs)
    vertices = p, w, y
    choices = [table.lookup((r, vertices[k-2], vertices[k-1])) for k in range(3)]
    for faces in product(*choices):
        if any(table.edge_id(faces[k], r, vertices[k-1])
               != table.edge_id(faces[(k+1) % 3], r, vertices[k-1]) for k in range(3)):
            continue
        trial = R.Triangulation3(result)
        triangle_cap(trial, new_refs, r, vertices, faces)
        if trial.isValid() and trial.isClosed() and trial.isSphere():
            assert trial.size() == before + 10
            return trial, new_refs
    raise AssertionError("Found the opposite gate but no primitive triangle filling")


def check_receipts(tri, refs, q, r, p, pairs):
    table = FaceTable(tri, refs)
    (working,) = incident_edges(tri, table, q, r)
    for w, y in pairs:
        assert any(tri.edge(e).degree() == 4 for e in incident_edges(tri, table, w, y))
        assert {table.edge_id(f, q, r) for f in table.lookup((q, r, w))} == {working}
    if len({w for w, _ in pairs}) == 1:
        w = pairs[0][0]
        rp_ids = incident_edges(tri, table, r, p)
        rw_ids = {table.edge_id(f, r, w) for f in table.lookup((q, r, w))}
        assert len(rp_ids) == len(rw_ids) == len(pairs) + 1
        assert rp_ids == {table.edge_id(f, r, p) for f in table.lookup((r, p, w))
                          if table.edge_id(f, r, w) in rw_ids}


def run(n, pairs, blocked=None):
    tri, refs, sites = setup(n)
    done = []
    for j, (a, b) in enumerate(pairs):
        w, y = sites[a], sites[b]
        tri, refs = opposite_write(tri, refs, 0, 1, 2, w, y, 100+j)
        done.append((w, y))
        check_receipts(tri, refs, 0, 1, 2, done)
    if blocked is not None:
        a, b = blocked
        assert gates(tri, refs, 0, 1, 2, sites[a], sites[b]) is None


if __name__ == "__main__":
    for n in (7, 10, 16):
        for separation in range(1, n):
            run(n, [(0, separation)])
    run(20, [(2, j) for j in (11, 5, 14, 7, 1, 15, 3, 17)])
    run(20, [(2, 11), (5, 8), (14, 16)])
    run(20, [(2, 11)], blocked=(5, 14))
    print("All primitive opposite-triangle fillings and material receipts verified.")
