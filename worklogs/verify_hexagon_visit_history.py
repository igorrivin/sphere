"""Write and decode an ordered sequence of visits at one source of a polygon join."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations

from verify_folding_an_embedded_bigon import R, disk_sides
from verify_single_rail_path_writes import other, pillow_wings, polygon_stock, split_pillow_tip


def fold_hexagon(tri, wings):
    """Reflect the disk with boundary O-W1-U1-G-U2-W2, fixing O and G."""
    panels = []
    for shore, (k, (o, u, w, g)) in enumerate(wings):
        # Abstract boundary labels: O=0, G=1, then the two W,U pairs.
        wi, ui = 2+2*shore, 3+2*shore
        panels.append((k, [o, u, w, g], [0, ui, wi]))
        panels.append((k, [o, u, g, w], [0, ui, 1]))

    images, edge_flags = defaultdict(set), defaultdict(list)
    sides, cuts = [], {}
    for index, (k, roles, labels) in enumerate(panels):
        tet = tri.tetrahedron(k)
        for j, label in enumerate(labels):
            images[label].add(tet.vertex(roles[j]).index())
        f = roles[3]
        peer, perm = tet.adjacentTetrahedron(f).index(), tet.adjacentGluing(f)
        sides.append([(k, roles), (peer, [perm[i] for i in roles])])
        for side, (cell, pts) in enumerate(sides[-1]):
            assert (cell, pts[3]) not in cuts
            cuts[cell, pts[3]] = index, side
        for a, b in combinations(range(3), 2):
            e = tet.edge(roles[a], roles[b]).index()
            edge_flags[e].append((index, 0, None, [a, b]))
    assert all(len(vs) == 1 for vs in images.values()) and len(set.union(*images.values())) == 6
    assert sorted(len(row) for row in edge_flags.values()) == [1]*6 + [2]*3
    halves = disk_sides(tri, edge_flags, cuts, sides)
    for k, roles, _ in panels:
        tri.tetrahedron(k).unjoin(roles[3])

    seams = defaultdict(list)
    for index, (_, _, names) in enumerate(panels):
        for a, b in combinations(range(3), 2):
            seams[tuple(sorted((names[a], names[b])))].append((index, 3-a-b))
    for half in halves:
        near, far = [[tri.newTetrahedron() for _ in panels] for _ in range(2)]
        for occurrences in seams.values():
            if len(occurrences) == 1:
                j, f = occurrences[0]
                near[j].join(f, far[j], R.Perm4())
            else:
                (j, f), (k, g) = occurrences
                src, dst = panels[j][2], panels[k][2]
                perm = R.Perm4(*[g if z == f else dst.index(src[z]) for z in range(3)], 3)
                for row in (near, far):
                    row[j].join(f, row[k], perm)
        for j, tet in enumerate(near):
            k, roles = sides[j][half[j]]
            tet.join(3, tri.tetrahedron(k), R.Perm4(*roles))
        for j in (0, 1):
            far[j].join(3, far[j+2], R.Perm4())
    assert tri.isValid() and tri.isClosed()


def write_visit(tri, size, dest):
    src = tri.tetrahedron(0)
    back, back_face = src.adjacentTetrahedron(1).index(), src.adjacentGluing(1)[1]
    before = tri.size()
    wings = pillow_wings(tri, 0, dest)
    # The original parameter tetrahedron on WX still has X at corner 2.
    x = tri.tetrahedron(size).vertex(2).index()
    distance_w, _ = split_pillow_tip(tri, wings, 2, 1, 3, 0, 0, via=x)
    distance_u, _ = split_pillow_tip(tri, wings, 1, 0, 3, 2, 2)
    fold_hexagon(tri, wings)
    flags = []
    for k, facet in ((0, 1), (back, back_face)):
        tet = tri.tetrahedron(k)
        cone, apex = tet.adjacentTetrahedron(facet), tet.adjacentGluing(facet)[facet]
        flags.append((cone.index(), apex))
    assert flags[0] != flags[1]
    assert len({tri.tetrahedron(k).vertex(a).index() for k, a in flags}) == 1
    assert distance_w == 2 and tri.size() == before + 26 + 2*distance_u
    return flags, distance_u


def read_history(tri, polygon, directed_root, markers, stop):
    """Inputs are finite incidence colours and roots. Markers have no paired or ordered IDs."""
    neighbours = defaultdict(set)
    for cell, a, b in polygon:
        tet = tri.tetrahedron(cell)
        x, y = [tet.vertex(i).index() for i in (a, b)]
        neighbours[x].add(y)
        neighbours[y].add(x)
    k, a, b = directed_root
    origin, second = [tri.tetrahedron(k).vertex(j).index() for j in (a, b)]
    assert all(len(row) == 2 for row in neighbours.values())
    cycle = [origin, second]
    while len(cycle) < len(neighbours):
        next_tip, = neighbours[cycle[-1]] - {cycle[-2]}
        cycle.append(next_tip)
    assert len(set(cycle)) == len(cycle) and origin in neighbours[cycle[-1]]
    ranks = {v: i for i, v in enumerate(cycle)}

    by_apex = defaultdict(set)
    for cell, apex in markers:
        by_apex[tri.tetrahedron(cell).vertex(apex).index()].add((cell, apex))
    assert all(len(row) == 2 for row in by_apex.values())
    front = tri.tetrahedron(0).adjacentTetrahedron(1)
    arrived = tri.tetrahedron(0).adjacentGluing(1)[1]
    output = []
    while (front.index(), arrived) != stop:
        current = front.index(), arrived
        assert current in markers and len(output) < len(by_apex)
        vertex = front.vertex(arrived)
        hits = set()
        for em in vertex.embeddings():
            tet, a = em.simplex(), em.vertex()
            hits.update(tet.vertex(j).index() for j in other(a))
        station, = (hits & ranks.keys()) - {origin}
        output.append(ranks[station])
        (k, f), = by_apex[vertex.index()] - {current}
        peer = tri.tetrahedron(k)
        front, arrived = peer.adjacentTetrahedron(f), peer.adjacentGluing(f)[f]
    assert len(output) == len(by_apex)
    return output[::-1]


def verify(size, visits, recognise=False):
    assert size >= 3 and all(0 < v < size for v in visits)
    assert len(set(visits)) == len(visits)
    tri = polygon_stock(size)
    source = tri.tetrahedron(0)
    stop = source.adjacentTetrahedron(1).index(), source.adjacentGluing(1)[1]
    polygon = {(k, 3, 1) for k in range(size)}
    markers, costs = set(), []
    for dest in visits:
        new, cost = write_visit(tri, size, dest)
        markers.update(new)
        costs.append(cost)
    assert read_history(tri, polygon, (0, 3, 1), markers, stop) == list(visits)
    assert tri.size() == 4*size + 26*len(visits) + 2*sum(costs)
    assert tri.isClosed() and tri.isConnected() and tri.isValid() and tri.isOrientable()
    if recognise:
        copy = R.Triangulation3(tri)
        copy.simplify()
        assert copy.isSphere()
    return tri.size(), costs


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--size', type=int, default=10)
    parser.add_argument('--visits', type=int, nargs='+', default=[5, 1, 7, 3, 8, 6, 4, 2, 9])
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    n, distances = verify(args.size, args.visits, args.recognise)
    print(f'{n} tetrahedra, secondary link distances {distances}')
