"""Read a fixed 76-cell replacement with twelve labelled ports and transplant it verbatim."""

from itertools import count

from verify_adjacent_connector_cusp import before_fill
from verify_recovered_station_edges import FaceTable, R, two_direction_book


def packet_indices(a, d, b):
    return [8 * position + j for position in (a, d, b) for j in range(4)]


class ConnectorPacket:
    def __init__(self):
        tri, refs, sites = two_direction_book(12)
        a, d, b = 2, 3, 9
        old = packet_indices(a, d, b)
        ports = {}
        for local, i in enumerate(old):
            tet = tri.tetrahedron(i)
            for f in range(4):
                other = tet.adjacentTetrahedron(f).index()
                if other not in old:
                    p = tet.adjacentGluing(f)
                    ports[other, p[f]] = local, f, p.inverse()
        before = tri.size()
        result, _ = before_fill(tri, refs, sites, sites[a], sites[b], sites[d], {sites[a]}, count(-1, -1))
        new = old + list(range(before, result.size()))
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
        assert len(self.exterior) == 12 and len(self.interior) * 2 + len(self.exterior) == 4 * 76

    def insert(self, tri, refs, sites, a, b, d, peeled, fresh):
        cells = packet_indices(sites.index(a), sites.index(d), sites.index(b))
        occupied = set(cells)
        table = FaceTable(tri, refs)
        safe = {}
        for tet in tri.tetrahedra():
            if tet.index() not in occupied:
                for j in range(4):
                    name = table.names[tet.vertex(j).index()]
                    safe.setdefault(name, (tet.index(), j))
        for site in (a, d, b):
            safe[site] = 8 * sites.index(site), 3
        assert safe.keys() == refs.keys()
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
        assert len(banks) == 12
        cells.extend(result.newTetrahedron().index() for _ in range(64))
        for i, f, j, p in self.interior:
            result.tetrahedron(cells[i]).join(f, result.tetrahedron(cells[j]), p)
        for i, f, old, old_f, transition in self.exterior:
            outside, old_glue = banks[cells[old], old_f]
            result.tetrahedron(cells[i]).join(f, result.tetrahedron(outside), old_glue * transition)
        assert result.isValid()
        refs.clear()
        refs.update(safe)
        named = {result.tetrahedron(i).vertex(j).index() for i, j in refs.values()}
        assert len(named) == len(refs)
        for vertex in result.vertices():
            if vertex.index() not in named:
                em = vertex.embedding(0)
                refs[next(fresh)] = em.simplex().index(), em.face()
        new_table = FaceTable(result, refs)
        small = new_table.names[result.tetrahedron(cells[0]).vertex(0).index()]
        assert small != 0 and len([v for v in result.vertices() if v.isIdeal()]) == 1
        return result, small
