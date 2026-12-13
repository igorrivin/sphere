"""Check a marking inside a retired relay that keeps its physical basal edge."""

from collections import defaultdict
from itertools import count

from verify_connector_support_homology import add_column, chain_data, triangle_data
from verify_double_folded_sensor_returns import fold, matching_bigon
from verify_filtered_lookup_run_repairs import cyclic_equal
from verify_independent_book_page_cuts import FaceTable, R
from verify_private_bridge_tree_fillings import edges_between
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
    a, b = columns[w]
    n = tri.size()
    assert tri.move02(*table.site(a, G, head), *table.site(b, G, head))
    table = FaceTable(tri, refs)
    tet = tri.tetrahedron(n)
    repeated = [k for k in range(4) if table.names[tet.vertex(k).index()] == tip]
    assert len(repeated) == 2
    z = next(fresh)
    tri, refs = split_loop(tri, refs, tet.edge(*repeated).index(), z)
    markers.append(z)
    chart(FaceTable(tri, refs), tip, head, markers)
    assert tri.size() == n + 4
    return tri, refs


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


def fixture(marked, chart_only=False):
    order = (3, 7, 2, 5, 1, 4, 0, 6)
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
        if marked and rank == 5:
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
        heads.append((w, b))
        if i % 2:
            table, t = retire(tri, refs, fresh, table, sensors[j], sites[14*j],
                              (heads[-2][0], w))
            retired.append((t, heads[-2][0]))
            if i == 1 and marked:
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
