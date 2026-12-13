"""Verify a rooted four-pair history using the two four-station relative tables."""

from itertools import count

from connector_four_station_replacement import G, Q, U, V, FourStationPacket
from verify_filtered_lookup_run_repairs import cyclic_equal, rings
from verify_private_bridge_tree_fillings import cap_fan, physical_face
from verify_recovered_station_edges import FaceTable, R, edges_between, two_direction_book


def check():
    targets = (3, 0, 2, 1)
    n = len(targets)
    tri, refs, sites = two_direction_book(4 * n + 2)
    fresh = count(-1, -1)
    packets = {arm: FourStationPacket(arm) for arm in (U, V)}
    used, choices = [], []
    for row, target in enumerate(targets):
        pad, a, d, b = 3 * row, 3 * row + 1, 3 * row + 2, 3 * n + target + 1
        t = FaceTable(tri, refs)
        source = physical_face(tri, t, 8 * a + 5, 3)
        remote = physical_face(tri, t, 8 * b + 5, 3)
        same = t.edge_id(source, G, U) == t.edge_id(remote, G, U)
        choices.append(same)
        base = tri.size()
        tri = packets[U if same else V].transplant(tri, refs, sites, (a, d, b, pad), fresh)
        table = FaceTable(tri, refs)
        if same:
            labels = (U, V)
            corners = ((8 * a + 3, 3), (8 * a + 5, 3))
        else:
            labels = (V, U, V, U)
            corners = ((8 * b + 5, 3), (base + 81, 3), (8 * a + 5, 3), (8 * d + 5, 3))
        faces = [physical_face(tri, table, *k) for k in corners]
        directions = [table.edge_id(f, G, name) for f, name in zip(faces, labels)]
        assert len(set(directions)) == len(labels)
        assert all(table.edge_id(faces[i - 1], G, name) == directions[i] for i, name in enumerate(labels))
        cap_fan(tri, refs, G, labels, faces, next(fresh))
        assert tri.isValid() and tri.isClosed()
        copy = R.Triangulation3(tri)
        copy.simplify()
        assert copy.isSphere()
        used.append((sites[a], sites[pad], sites[b], sites[d]))
        table = FaceTable(tri, refs)
        for centre, local, far, anchor in used:
            assert all(edges_between(tri, table, centre, x) for x in (local, far, anchor))
        numbered = {x for _, local, far, _ in used for x in (local, far)}
        assert any(cyclic_equal([x for x in rim if x in numbered], sorted(numbered))
                   for rim in rings(tri, refs, Q, U))
    assert choices == [True, True, False, False] and tri.size() == 512
    print('Four paired receipts on the numerical qu rim in a recognized sphere of 512 tetrahedra.')


if __name__ == '__main__':
    check()
