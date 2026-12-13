"""Read a fixed 76-cell replacement with twelve labelled ports and transplant it verbatim."""

from itertools import count

from verify_adjacent_connector_cusp import before_fill
from verify_recovered_station_edges import FaceTable, R, two_direction_book


def packet_indices(*positions):
    return [8 * position + j for position in positions for j in range(4)]


class StationPacket:
    """Record and transplant the relative face table of a fixed station replacement."""

    def __init__(self, tri, result, positions):
        old = packet_indices(*positions)
        ports = {}
        for local, i in enumerate(old):
            tet = tri.tetrahedron(i)
            for f in range(4):
                other = tet.adjacentTetrahedron(f).index()
                if other not in old:
                    p = tet.adjacentGluing(f)
                    ports[other, p[f]] = local, f, p.inverse()
        self.extra = result.size() - tri.size()
        new = old + list(range(tri.size(), result.size()))
        self.interior, self.exterior = [], []
        index = {cell: local for local, cell in enumerate(new)}
        for local, i in enumerate(new):
            tet = result.tetrahedron(i)
            for f in range(4):
                other = tet.adjacentTetrahedron(f).index()
                p = tet.adjacentGluing(f)
                if other in index:
                    neighbour = index[other]
                    if (local, f) < (neighbour, p[f]):
                        self.interior.append((local, f, neighbour, p))
                else:
                    original, original_f, back = ports[other, p[f]]
                    self.exterior.append((local, f, original, original_f, back * p))
        assert len(self.exterior) == len(old)
        assert len(self.interior) * 2 + len(self.exterior) == 4 * len(new)

    def transplant(self, tri, refs, sites, positions, fresh):
        cells = packet_indices(*positions)
        occupied = set(cells)
        table = FaceTable(tri, refs)
        safe = {}
        for tet in tri.tetrahedra():
            if tet.index() not in occupied:
                for j in range(4):
                    name = table.names[tet.vertex(j).index()]
                    safe.setdefault(name, (tet.index(), j))
        for position in positions:
            safe[sites[position]] = 8 * position, 3
        assert safe.keys() == refs.keys()
        result = self.replace_cells(tri, cells)
        refs.clear()
        refs.update(safe)
        named = {result.tetrahedron(i).vertex(j).index() for i, j in refs.values()}
        assert len(named) == len(refs)
        for vertex in result.vertices():
            if vertex.index() not in named:
                em = vertex.embedding(0)
                refs[next(fresh)] = em.simplex().index(), em.face()
        return result

    def replace_cells(self, tri, cells):
        """Replace indexed station cells, allowing previously distinct vertices to merge."""
        cells = list(cells)
        occupied = set(cells)
        result = R.Triangulation3(tri)
        banks = {}
        for i in cells:
            tet = result.tetrahedron(i)
            for f in range(4):
                other = tet.adjacentTetrahedron(f)
                if other is not None:
                    if other.index() not in occupied:
                        banks[i, f] = other.index(), tet.adjacentGluing(f)
                    tet.unjoin(f)
        assert len(banks) == len(self.exterior)
        cells.extend(result.newTetrahedron().index() for _ in range(self.extra))
        for i, f, j, p in self.interior:
            result.tetrahedron(cells[i]).join(f, result.tetrahedron(cells[j]), p)
        for i, f, old, old_f, transition in self.exterior:
            outside, old_glue = banks[cells[old], old_f]
            result.tetrahedron(cells[i]).join(f, result.tetrahedron(outside), old_glue * transition)
        assert result.isValid()
        return result


class ConnectorPacket(StationPacket):
    def __init__(self):
        tri, refs, sites = two_direction_book(12)
        a, d, b = 2, 3, 9
        result, _ = before_fill(tri, refs, sites, sites[a], sites[b], sites[d], {sites[a]}, count(-1, -1))
        super().__init__(tri, result, (a, d, b))
        assert self.extra == 64

    def insert(self, tri, refs, sites, a, b, d, peeled, fresh):
        positions = (sites.index(a), sites.index(d), sites.index(b))
        result = self.transplant(tri, refs, sites, positions, fresh)
        new_table = FaceTable(result, refs)
        small = new_table.names[result.tetrahedron(8 * positions[0]).vertex(0).index()]
        assert small != 0 and len([v for v in result.vertices() if v.isIdeal()]) == 1
        return result, small
