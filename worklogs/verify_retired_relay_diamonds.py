"""Check a marking inside a retired relay that keeps its physical basal edge."""

from collections import defaultdict
from itertools import count

from verify_connector_support_homology import add_column, chain_data, triangle_data
from verify_double_folded_sensor_returns import fold, matching_bigon
from verify_filtered_lookup_run_repairs import cyclic_equal
from verify_independent_book_page_cuts import FaceTable, R
from verify_private_bridge_tree_fillings import edges_between, physical_face
from verify_retired_pair_cores import crosscut_repairs, print_on_axis, retire, return_path
from verify_target_pillow_receiver_duals import G, Q, U, V
from verify_target_transport_of_the_connector_bridge import (
    ConnectorPacket, refan_cap_prefix, two_direction_book,
)
from verify_two_transfers_at_a_paired_source import close, install


def split_loop(tri, refs, axis, new):
    """Stellarly subdivide the degree-two loop by its local corner indices."""
    table = FaceTable(tri, refs)
    ends = {}
    for em in tri.edge(axis).embeddings():
        i = em.simplex().index()
        assert i not in ends
        ends[i] = tuple(em.vertices()[k] for k in (0, 1))
    assert len(ends) == 2 and tri.edge(axis).vertex(0) == tri.edge(axis).vertex(1)
    output = R.Triangulation3()
    children, witnesses = {}, {}
    for tet in tri.tetrahedra():
        i = tet.index()
        for omitted in ends.get(i, (None,)):
            j = output.newTetrahedron().index()
            children[i, omitted] = j
            for k in range(4):
                name = new if k == omitted else table.names[tet.vertex(k).index()]
                witnesses[name] = j, k
    for tet in tri.tetrahedra():
        i = tet.index()
        if i in ends:
            a, b = ends[i]
            output.tetrahedron(children[i, a]).join(
                b, output.tetrahedron(children[i, b]), R.Perm4(a, b)
            )
        for f in range(4):
            g = tet.adjacentGluing(f)
            j = tet.adjacentTetrahedron(f).index()
            if (i, f) >= (j, g[f]):
                continue
            for omitted in ends.get(i, (None,)):
                if f in ends.get(i, ()) and f != omitted:
                    continue
                if j not in ends:
                    mate = None
                elif g[f] in ends[j]:
                    mate = g[f]
                else:
                    mate = g[omitted]
                output.tetrahedron(children[i, omitted]).join(
                    f, output.tetrahedron(children[j, mate]), g
                )
    assert output.size() == tri.size() + 2 and output.isValid()
    return output, witnesses


def chart(table, tip, head, markers):
    """Recover the two Gt directions and the path of physical GW directions."""
    groups = defaultdict(list)
    for face in table.lookup((G, tip, head)):
        groups[table.edge_id(face, G, head)].append(face)
    columns = {w: pair for w, pair in groups.items() if len(pair) == 2
               and len({table.edge_id(f, G, tip) for f in pair}) == 2}
    assert len(columns) == len(markers) + 1
    all_faces = [f for pair in columns.values() for f in pair]
    assert len({table.edge_id(f, G, tip) for f in all_faces}) == 2
    assert len({table.edge_id(f, tip, head) for f in all_faces}) == 1
    links = []
    for z in markers:
        pair = table.lookup((G, head, z))
        assert len(pair) == 2
        assert len({table.edge_id(f, G, z) for f in pair}) == 1
        assert len({table.edge_id(f, head, z) for f in pair}) == 1
        adjacent = {table.edge_id(f, G, head) for f in pair}
        assert len(adjacent) == 2 and adjacent <= columns.keys()
        links.append(adjacent)
    if links:
        assert set.union(*links) == columns.keys()
        for i, a in enumerate(links):
            for j in range(i):
                assert len(a & links[j]) == int(j + 1 == i)
    return columns, links


def extend_chart(tri, refs, tip, head, markers, fresh):
    table = FaceTable(tri, refs)
    columns, links = chart(table, tip, head, markers)
    if len(links) < 2:
        w = min(links[-1] if links else columns)
    else:
        w, = links[-1] - links[-2]
    tri, refs, z = insert_diamond(tri, refs, tip, head, columns[w], fresh)
    markers.append(z)
    chart(FaceTable(tri, refs), tip, head, markers)
    return tri, refs


def insert_diamond(tri, refs, tip, head, pair, fresh):
    table = FaceTable(tri, refs)
    a, b = pair
    for x, y in ((G, head), (tip, head)):
        assert table.edge_id(a, x, y) == table.edge_id(b, x, y)
    assert table.edge_id(a, G, tip) != table.edge_id(b, G, tip)
    n = tri.size()
    assert tri.move02(*table.site(a, G, head), *table.site(b, G, head))
    table = FaceTable(tri, refs)
    tet = tri.tetrahedron(n)
    repeated = [k for k in range(4) if table.names[tet.vertex(k).index()] == tip]
    assert len(repeated) == 2
    z = next(fresh)
    tri, refs = split_loop(tri, refs, tet.edge(*repeated).index(), z)
    assert tri.size() == n + 4
    return tri, refs, z


def reset_banks(tri, refs, table, fresh, z, head, centre):
    vertex = tri.tetrahedron(refs[z][0]).vertex(refs[z][1])
    corners = [(em.simplex().index(), em.face()) for em in vertex.embeddings()]
    groups = defaultdict(list)
    for f in table.lookup((G, head, z)):
        groups[table.edge_id(f, G, z)].append(f[:2])
    assert sorted(map(len, groups.values())) == [2, 2]
    for flags in groups.values():
        a, b = (physical_face(tri, table, *f) for f in flags)
        daughter, = (set(a[2]) & set(b[2])) - {G, head}
        for x, y in ((G, daughter), (head, daughter)):
            assert table.edge_id(a, x, y) == table.edge_id(b, x, y)
        assert table.edge_id(a, G, head) != table.edge_id(b, G, head)
        table = fold(tri, refs, fresh, [a, b], (G, head))
    daughters = {table.names[tri.tetrahedron(i).vertex(k).index()] for i, k in corners}
    saved, = [name for name in daughters if edges_between(tri, table, name, centre)
              and edges_between(tri, table, name, head)]
    return table, saved


def marked_path(table, head, names):
    start, end = (table.edge_id(f, G, V) for f in (head[-1], head[0]))
    paths = [(start, {start}, [])]
    for a, b in zip(names, names[1:]):
        next_paths = []
        for f in table.lookup((G, a, b)):
            x, y = (table.edge_id(f, G, k) for k in (a, b))
            for current, seen, old in paths:
                if current == x and y not in seen:
                    next_paths.append((y, seen | {y}, old + [f]))
        paths = next_paths
    return [faces for x, _, faces in paths if x == end]


def fixture(marked, chart_only=False, word=None):
    order = (3, 7, 2, 5, 1, 4, 0, 6)
    landmark_count, readings = 0, []
    if word is not None:
        landmark_count = max(word) + 2
        k = len(word)
        m = landmark_count + k
        highs = [*range(k, m), *range(k)]
        order = tuple(v for i, x in enumerate(highs) for v in (m-1-i, m+x))
    n = len(order)
    target_start = 7*n + 4
    tri, refs, sites = two_direction_book(12*n + 7)
    fresh, packet = count(-1, -1), ConnectorPacket()
    sensors, retired, heads, tails, markers = [], [], [], set(), []
    for j in range(n//2):
        base = 14*j
        tri, table, s, head, first = install(
            tri, refs, sites, (base, base+1, base+12), packet, fresh
        )
        close(tri, refs, table, s, head, first, base, sites[base], [], [], fresh)
        sensors.append(s)
    for i, rank in enumerate(order):
        j = i//2
        source = 14*j + 2 + 4*(i % 2)
        a, b = sites[source], sites[target_start+5*rank]
        tri, table, c, head, first = install(
            tri, refs, sites, (source, source+1, target_start+5*rank), packet, fresh
        )
        faces, names = return_path(table, head, sensors[j:], retired)
        data_write = word is not None and i % 2 and j >= landmark_count
        if marked and data_write:
            tip, hub = retired[word[j-landmark_count]]
            k = names.index(hub)
            assert names[k-1:k+2] == [tip, hub, tip]
            tri, refs, z = insert_diamond(tri, refs, tip, hub, faces[k-1:k+1], fresh)
            table = FaceTable(tri, refs)
            names[k:k+1] = [hub, z, hub]
            routes = marked_path(table, head, names)
            assert routes
            faces = routes[0]
        elif marked and word is None and rank == 5:
            t, w = retired[0]
            k = names.index(w)
            assert names[k-1:k+2] == [t, w, t]
            names[k:k+1] = [w, markers[0], w]
            routes = marked_path(table, head, names)
            assert len(routes) == 2
            faces = routes[0]
        w, start, length = close(tri, refs, table, c, head, first, source, a,
                                 faces, names[:-1], fresh)
        if length > 5:
            tails.add(w)
            old, w = w, next(fresh)
            refan_cap_prefix(tri, refs, start, length, old,
                             ['target', Q, a, 'source', sensors[j], 'outside'], w)
        table = FaceTable(tri, refs)
        table = fold(tri, refs, fresh, table.lookup((V, a, c)), (V, c))
        pair, = matching_bigon(table, table.lookup((G, V, c)),
                               [(V, c), (G, c)], (G, V))
        table = fold(tri, refs, fresh, pair, (G, V))
        table = print_on_axis(tri, refs, table, (Q, V), b, w)
        if marked and data_write:
            table, saved = reset_banks(tri, refs, table, fresh, z, hub, old)
            readings.append((old, saved, hub, rank))
        heads.append((w, b))
        if i % 2:
            table, t = retire(tri, refs, fresh, table, sensors[j], sites[14*j],
                              (heads[-2][0], w))
            retired.append((t, heads[-2][0]))
            if i == 1 and marked and word is None:
                for _ in range(3 if chart_only else 1):
                    tri, refs = extend_chart(tri, refs, t, heads[-2][0], markers, fresh)
                if chart_only:
                    return
    assert tri.isClosed() and tri.isValid()
    faces = set()
    for tet in tri.tetrahedra():
        if all(table.names[tet.vertex(k).index()] not in tails for k in range(4)):
            faces.update(tet.triangle(k).index() for k in range(4))
    edges, boundaries = triangle_data(tri)
    present, basis, rank = chain_data(tri, faces, edges, boundaries)
    if word is not None:
        if not marked:
            return rank
        tip, hub = retired[landmark_count-1]
        rail, = edges_between(tri, table, tip, hub)
        numerical = set()
        ring = []
        by_centre = {h: position for h, _, _, position in readings}
        for em in rail.embeddings():
            tet = em.simplex()
            numerical.update(tet.triangle(f).index() for f in range(4))
            name = table.names[tet.vertex(em.vertices()[2]).index()]
            if name in by_centre:
                ring.append(by_centre[name])
        expected = sorted(by_centre.values())
        assert cyclic_equal(ring, expected + expected[::-1])
        present, _, rim_rank = chain_data(tri, faces | numerical, edges, boundaries)
        wings = set()
        for h, saved, hub, _ in readings:
            assert len(edges_between(tri, table, h, saved)) == 1
            e, = edges_between(tri, table, saved, hub)
            assert e.index() in present
            choices = [f for f in table.lookup((G, h, saved))
                       if all(table.edge_id(f, G, v) in present for v in (h, saved))]
            assert choices
            f = choices[0]
            wings.add(tri.tetrahedron(f[0]).triangle(f[1]).index())
        assert len(wings) == len(word)
        selected = faces | numerical | wings
        present, basis, decoded_rank = chain_data(tri, selected, edges, boundaries)
        single, _ = crosscut_repairs(tri, table, tails, present, basis)
        final = chain_data(tri, selected | single, edges, boundaries)[2]
        return rank, rim_rank, decoded_rank, len(single), final
    single, _ = crosscut_repairs(tri, table, tails, present, basis.copy())
    remaining = chain_data(tri, faces | single, edges, boundaries)[2]
    image = 0
    for (w, b), (s, d) in zip(heads[::2], heads[1::2]):
        cycle = 0
        for a, x in ((Q, b), (b, w), (w, s), (s, d), (d, Q)):
            e, = edges_between(tri, table, a, x)
            assert e.index() in present
            cycle ^= 1 << e.index()
        image += add_column(basis, cycle)
    rail, = {table.edge_id(f, Q, U) for _, b in heads for f in table.lookup((Q, U, b))}
    targets = [sites[target_start+5*k] for k in range(n)]
    around = [table.names[e.simplex().vertex(e.vertices()[2]).index()]
              for e in tri.edge(rail).embeddings()]
    assert cyclic_equal([x for x in around if x in targets], targets)
    return tri.size(), rank, image, len(single), remaining


if __name__ == '__main__':
    fixture(True, chart_only=True)
    print('Three markings give four ordinary directions on one true tW edge.')
    baseline, marked = fixture(False), fixture(True)
    assert baseline[1:] == (0, 0, 0, 0)
    assert marked[0] == baseline[0] + 8 and marked[1:] == (2, 0, 8, 0)
    print('Tetrahedra, core rank, protected cycle rank, repair faces, final rank')
    print('Ordinary', *baseline)
    print('Marked', *marked)
    word = (0, 1, 0, 1)
    assert fixture(False, word=word) == 0
    result = fixture(True, word=word)
    assert result == (6, 9, 9, 24, 0)
    print('Double reset 0101: core, register and decoded ranks, repair faces, final rank')
    print(*result)
    block = fixture(True, word=(0, 0, 0))
    assert block == (2, 4, 4, 12, 0)
    print('Double reset 000', *block)
