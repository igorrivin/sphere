"""Coalesce both child fans of a four-pole chart by explicit corner registrations."""

from ast import literal_eval

from verify_filtered_lookup_run_repairs import partition, rake, rings, seed
from verify_independent_book_page_cuts import FaceTable, R
from verify_link_source_propagation import incident_edges
from verify_shared_class_carrier import tetra_roles
from verify_transport_packet_on_rank_carrier import glue, mate


def opposite_corners(tri, labels, face):
    i, f, _ = face
    a = i, f, labels[i]
    j, g, _ = mate(tri, a)
    return (a, (j, g, labels[j])), (labels[i][f], labels[j][g])


def coalesce(tri, refs, front, back, owner, opposite, new_labels):
    """Make back-owner follow front-owner by matching actual adjacent station corners."""
    table = FaceTable(tri, refs)
    labels = tetra_roles(tri, refs)
    destinations = []
    for f in table.lookup((front, owner, opposite)):
        _, ends = opposite_corners(tri, labels, f)
        destinations.append(ends)
    by_end = {}
    old_pairs = []
    for f in table.lookup((back, owner, opposite)):
        pair, ends = opposite_corners(tri, labels, f)
        old_pairs.append(pair)
        for end, bank in zip(ends, pair):
            assert end not in by_end
            by_end[end] = bank
    assert len(new_labels) == len(destinations) == len(old_pairs)
    for (i, f, _), _ in old_pairs:
        tri.tetrahedron(i).unjoin(f)
    for left, right in destinations:
        glue(tri, by_end[left], by_end[right])

    # Relabel only the old opposite vertex, one name for each new true component.
    refs.clear()
    copies = {}
    for i, row in labels.items():
        for j, role in enumerate(row):
            if role == opposite:
                physical = tri.tetrahedron(i).vertex(j).index()
                if physical not in copies:
                    copies[physical] = new_labels[len(copies)]
                role = copies[physical]
            refs[role] = i, j
    assert len(copies) == len(new_labels) and tri.isSphere()
    table = FaceTable(tri, refs)
    assert len(incident_edges(tri, table, front, owner)) == 1
    assert len(incident_edges(tri, table, back, owner)) == 1
    return old_pairs


def flip_to_diagonal(tri, refs, left, right, a, b):
    """The chosen overlaid diagonal is named by actual endpoints."""
    table = FaceTable(tri, refs)
    edge, = incident_edges(tri, table, left, right)
    old_count = len(incident_edges(tri, table, a, b))
    labels = tetra_roles(tri, refs)
    for axis in (0, 1):
        out = R.Triangulation3(tri)
        for tet in out.tetrahedra():
            tet.setDescription(repr(labels[tet.index()]))
        if not out.move44(out.edge(edge), axis):
            continue
        new_refs = {}
        for tet in out.tetrahedra():
            if tet.description():
                for k, role in enumerate(literal_eval(tet.description())):
                    new_refs[role] = tet.index(), k
        assert len(new_refs) == len(refs)
        table = FaceTable(out, new_refs)
        if len(incident_edges(out, table, a, b)) == old_count + 1:
            return out, new_refs
    raise ValueError(f"No physical 4-4 diagonal {a}, {b} at edge {left}, {right}")


def discard_seams(tri, refs, owner, copies, front, back):
    bypasses = []
    for copy in copies:
        (ring,) = rings(tri, refs, owner, copy)
        ends = [v for v in ring if v not in (front, back)]
        assert len(ring) == 4 and len(ends) == 2
        tri, refs = flip_to_diagonal(tri, refs, owner, copy, *ends)
        bypasses.append(tuple(ends))
    return tri, refs, bypasses


def reciprocal(tri, refs, q, w, u, g, x, v, g_copies, x_copies, gates):
    """Input is the first fork. A gate is one genuine interior station edge per gap."""
    old_count = tri.size()
    coalesce(tri, refs, q, w, u, g, g_copies)
    tri, refs, active_seams = discard_seams(tri, refs, u, g_copies, q, w)
    used = set()
    for a, b in gates:
        (ring,) = rings(tri, refs, a, b)
        (gap,) = set(ring) & set(g_copies)
        assert set(ring) == {q, w, x, gap}
        assert gap not in used
        used.add(gap)
        tri, refs = flip_to_diagonal(tri, refs, a, b, x, gap)
    assert used == set(g_copies)
    rake(tri, refs, q, x, g_copies, v)
    coalesce(tri, refs, q, w, v, x, x_copies)
    tri, refs, other_seams = discard_seams(tri, refs, v, x_copies, q, w)
    assert tri.size() == old_count and tri.isSphere()
    for pole in (u, v):
        a, = rings(tri, refs, q, pole)
        b, = rings(tri, refs, w, pole)
        assert len(a) == len(b) == len(set(a))
        assert any(b == order[j:] + order[:j] for order in (a, a[::-1])
                   for j in range(len(a)))
    return tri, refs, active_seams, other_seams


def example(k):
    q, g, w, x, u, v = 0, 1, 2, 3, 201, 202
    tri, refs, sites = seed(7*k+3)
    intervals = [(1+7*j, 5+7*j, 2+7*j) for j in range(k)]
    partition(tri, refs, sites, g, q, w, intervals, 101, u)
    # These gates lie strictly inside distinct complementary runs.
    gates = [(sites[6+7*j], sites[7+7*j]) for j in range(k)]
    tri, refs, first, second = reciprocal(tri, refs, q, w, u, g, x, v,
                                          list(range(400, 400+k)), list(range(500, 500+k)),
                                          gates)
    for a, b in first:
        assert set(rings(tri, refs, a, b)[0]) == {q, w, u, v}
    return tri, refs, sites, first, second


if __name__ == "__main__":
    for k in (2, 3, 4, 8):
        tri, refs, sites, a, b = example(k)
        print(f"{k} runs, {tri.size()} tetrahedra, two clean children, {len(a)+len(b)} seam flips")
