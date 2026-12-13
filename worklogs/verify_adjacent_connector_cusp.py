"""Record two absolute station edges, fold the source pages, and read a slope on the cusp."""

from collections import defaultdict
from itertools import count, permutations

from verify_filtered_lookup_run_repairs import cyclic_equal, rings
from verify_folding_an_embedded_bigon import disk_sides, join_cone_sides
from verify_recovered_station_edges import FaceTable, R, edges_between, recovered_write, two_direction_book
from verify_spent_paths_direct_crossed_lunes import cap_fan
from verify_unknotted_crossed_lune import material_loops


def fold_source_pages(tri, refs, old_faces):
    # The two abstract copies of G, labelled 1 and 6, have different directions to u,v.
    # In the ambient triangulation the two abstract G corners are the same vertex.
    triangles = [(0, 1, 4), (0, 1, 5), (4, 5, 0), (4, 5, 6)]
    boundary = [4, 1, 5, 6]
    triangles += [(x, boundary[(j + 1) % 4], 7) for j, x in enumerate(boundary)]
    sphere = R.Triangulation2()
    cells = [sphere.newTriangle() for _ in triangles]
    pending = {}
    for i, row in enumerate(triangles):
        for f in range(3):
            edge = frozenset(row) - {row[f]}
            if edge in pending:
                j, k = pending.pop(edge)
                perm = R.Perm3(*[k if a == f else triangles[j].index(row[a]) for a in range(3)])
                cells[i].join(f, cells[j], perm)
            else:
                pending[edge] = i, f
    assert not pending and sphere.isClosed() and sphere.eulerChar() == 2

    table = FaceTable(tri, refs)
    sides, cuts, incidences = [], {}, defaultdict(list)
    material = {}
    for i, (t, f) in enumerate(old_faces):
        tet = tri.tetrahedron(t)
        neighbour = tet.adjacentTetrahedron(f)
        physical = {table.names[tet.vertex(k).index()]: k for k in range(4) if k != f}
        corners = [physical[1 if x == 6 else x] for x in triangles[i]] + [f]
        relabel = tet.adjacentGluing(f)
        pair = [(t, corners), (neighbour.index(), [relabel[x] for x in corners])]
        for bank, (index, pos) in enumerate(pair):
            assert (index, pos[3]) not in cuts
            cuts[index, pos[3]] = i, bank
        sides.append(pair)
        for k in range(3):
            remaining = [j for j in range(3) if k != j]
            a, b = remaining
            edge = tet.edge(corners[a], corners[b]).index()
            abstract = frozenset((triangles[i][a], triangles[i][b]))
            assert abstract not in material or material[abstract] == edge
            material[abstract] = edge
            incidences[edge].append((i, k, None, remaining))
    assert len(set(material.values())) == len(material)
    banks = disk_sides(tri, incidences, cuts, sides)
    before = tri.size()
    for (t, cs), _ in sides:
        tri.tetrahedron(t).unjoin(cs[3])
    for bank in banks:
        cones = [tri.newTetrahedron() for _ in cells]
        join_cone_sides(sphere, cones)
        for i, side in bank.items():
            t, cs = sides[i][side]
            cones[i].join(3, tri.tetrahedron(t), R.Perm4(*cs))
        for j in range(2):
            cones[4 + j].join(3, cones[7 - j], R.Perm4(1, 0, 2, 3))
    assert tri.size() == before + 16 and tri.isValid()


def name_daughters(tri, refs, original_q_corners, sites, peeled, fresh):
    known = {tri.tetrahedron(i).vertex(j).index(): role for role, (i, j) in refs.items()}
    assert len(known) == len(refs)
    for vertex in tri.vertices():
        if vertex.index() not in known:
            corner = vertex.embedding(0)
            role = next(fresh)
            known[vertex.index()] = role
            refs[role] = corner.simplex().index(), corner.face()
    daughters = {known[tri.tetrahedron(i).vertex(j).index()] for i, j in original_q_corners}
    assert len(daughters) == 2
    expected = [s for s in sites if s not in peeled]
    large, = [q for q in daughters if any(cyclic_equal([s for s in ring if s in sites], expected)
                                          for ring in rings(tri, refs, q, 4))]
    small, = daughters - {large}
    refs[large], refs[0] = refs[0], refs[large]
    return large if small == 0 else small


def before_fill(tri, refs, sites, connector, target, anchor, peeled, fresh):
    start = tri.size()
    tri = recovered_write(tri, refs, 0, 1, 4, 4, connector, target, next(fresh), fresh)
    tri = recovered_write(tri, refs, 4, 5, 0, 1, connector, anchor, next(fresh), fresh)
    position = 8 * sites.index(connector)
    faces = [(i, 3) for i in (start + 4, (position - 1) % (8 * len(sites)), start + 26, position + 5)]
    old = FaceTable(tri, refs)
    old_q = [(tet.index(), j) for tet in tri.tetrahedra() for j in range(4)
             if old.names[tet.vertex(j).index()] == 0]
    fold_source_pages(tri, refs, faces)
    small = name_daughters(tri, refs, old_q, sites, peeled, fresh)
    ideal, = [v for v in tri.vertices() if v.isIdeal()]
    assert ideal.linkEulerChar() == 0 and FaceTable(tri, refs).names[ideal.index()] == 1
    return tri, small


def explicit_fill(tri, refs, connector, small, fresh):
    table = FaceTable(tri, refs)
    choices = [(5, small, connector, 0)]
    # On crossing the first old interval the last corner can be an old auxiliary.
    roots = sorted(set(refs) - {0, 1, 4, 5, connector})
    choices.extend((5, connector, 0, 5, x) for x in roots)
    for tips in choices:
        for polygon in material_loops(table, 1, tips):
            capped, new = R.Triangulation3(tri), dict(refs)
            cap_fan(capped, new, 1, tips, polygon, next(fresh))
            if capped.isClosed() and capped.homology().isTrivial():
                assert capped.isSphere()
                return capped, new, len(tips)
    raise ValueError("No sphere filling in the prescribed list of slope words")


def check_examples():
    signatures = set()
    for matching in permutations(range(2)):
        tri, refs, sites = two_direction_book(6)
        fresh, peeled, contacts, lengths = count(-1, -1), set(), [], []
        for i, j in enumerate(matching):
            a, d, b = sites[2 * i], sites[2 * i + 1], sites[4 + j]
            peeled.add(a)
            contacts.extend(((a, b), (a, d)))
            tri, small = before_fill(tri, refs, sites, a, b, d, peeled, fresh)
            assert tri.isSolidTorus()
            tri, refs, length = explicit_fill(tri, refs, a, small, fresh)
            lengths.append(length)
            table = FaceTable(tri, refs)
            for x, y in contacts:
                e, = edges_between(tri, table, x, y)
                assert e.degree() == 2
            ring, = rings(tri, refs, 0, 4)
            assert cyclic_equal([x for x in ring if x in sites], [x for x in sites if x not in peeled])
        signatures.add(tri.isoSig())
        print(f"Matching {matching}, cap lengths {lengths}, {tri.size()} tetrahedra")
    assert len(signatures) == 2


if __name__ == "__main__":
    check_examples()
