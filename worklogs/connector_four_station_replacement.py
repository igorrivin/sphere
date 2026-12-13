"""Two fixed four-station packets with a pair of receipt edges on one bank."""

from itertools import count

from connector_three_packet_replacement import StationPacket
from verify_adjacent_connector_cusp import fold_source_pages, name_daughters
from verify_private_bridge_tree_fillings import physical_face, triangle_id
from verify_recovered_station_edges import FaceTable, recovered_write, two_direction_book
from verify_two_transfers_at_a_paired_source import cut_link

Q, G, U, V = 0, 1, 4, 5
POSITIONS = (2, 3, 7, 1)  # A, D, B, R, with R immediately before A.


def four_station_reference(auxiliary):
    """Return the original and the replaced reference, its material names and sites."""
    if auxiliary not in (U, V):
        raise ValueError("The second write uses the U or V auxiliary.")
    old, refs, sites = two_direction_book(10)
    pos, _, _, pad = POSITIONS
    a, d, b, r = (sites[k] for k in POSITIONS)
    fresh = count(-1, -1)
    base = old.size()
    tri = recovered_write(old, refs, Q, G, U, U, a, b, next(fresh), fresh)
    table = FaceTable(tri, refs)
    # Both qGA faces exist after the first write, with different true qG edges.
    source = (base + 7, 2) if auxiliary == U else (8 * pos + 1, 2)
    gates = (physical_face(tri, table, *source), physical_face(tri, table, 8 * pad + 1, 2))
    tri = recovered_write(tri, refs, Q, G, auxiliary, auxiliary, a, r, next(fresh), fresh,
                          gate_faces=gates)
    third = tri.size()
    tri = recovered_write(tri, refs, U, V, Q, G, a, d, next(fresh), fresh)
    table = FaceTable(tri, refs)
    q_corners = [(cell.index(), j) for cell in tri.tetrahedra() for j in range(4)
                 if table.names[cell.vertex(j).index()] == Q]
    fold_source_pages(tri, refs, [(base + 4, 3), (8 * pos - 1, 3), (third + 4, 3), (8 * pos + 5, 3)])
    name_daughters(tri, refs, q_corners, sites, {a}, fresh)
    assert tri.isValid() and tri.isSolidTorus() and tri.size() == base + 86
    table = FaceTable(tri, refs)
    c, = [name for name in refs if len(table.lookup((a, V, name))) == 2
          and len(table.lookup((G, V, name))) == 2]
    cuts = {triangle_id(tri, f) for f in table.lookup((a, V, c))}
    sizes, banks = cut_link(tri, table, refs[a], cuts, (r, b, d))
    assert sorted(sizes) == [6, 28] and banks[r] == banks[b] != banks[d]
    return old, tri, refs, sites


class FourStationPacket(StationPacket):
    def __init__(self, auxiliary):
        original, replacement, refs, sites = four_station_reference(auxiliary)
        super().__init__(original, replacement, POSITIONS)
        # The four port cone tips retain their original characteristic corners.
        table = FaceTable(replacement, refs)
        for i in POSITIONS:
            assert table.names[replacement.tetrahedron(8 * i).vertex(3).index()] == sites[i]
        assert len(self.exterior) == 16 and self.extra == 86
