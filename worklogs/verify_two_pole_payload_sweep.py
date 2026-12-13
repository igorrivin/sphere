"""Construct a prescribed sweep and check its surviving three-edge receipts in Regina."""

from argparse import ArgumentParser
from collections import Counter
import random

from verify_folding_an_embedded_bigon import R
from verify_padded_crossing_receiver_pairs import insert_pillow
from verify_renewable_midpoint_spares import subdivide_ear
from verify_single_rail_path_writes import (
    fold_wings, link_edges, other, polygon_stock, split_vertex,
)


def vertex(tet, corner):
    return tet.vertex(corner).index()


def free_gap(tri, width, gap):
    """Return P,Q,U,G,s,t exactly when the four stock cells form the required octahedron."""
    cells = [tri.tetrahedron(gap + row * width) for row in range(4)]
    if cells[0].edge(1, 3).degree() != 4:
        return None
    p, q = vertex(cells[0], 0), vertex(cells[1], 2)
    u, g = vertex(cells[0], 2), vertex(cells[2], 2)
    left, right = vertex(cells[0], 3), vertex(cells[0], 1)
    if len({p, q, u, g, left, right}) != 6:
        return None
    pairs = [{vertex(tet, 0), vertex(tet, 2)} for tet in cells]
    if pairs != [{p, u}, {q, u}, {q, g}, {p, g}]:
        return None
    return p, q, u, g, left, right


def exchange(tri, width, gap):
    """Change the diagonal of one octahedron in place, preserving exterior flags."""
    p, q, u, g, left, right = free_gap(tri, width, gap)
    parents = [row * width + gap for row in range(4)]
    boundary = {}
    for index in parents:
        cell = tri.tetrahedron(index)
        for face in (1, 3):
            peer = cell.adjacentTetrahedron(face).index()
            assert peer not in parents
            gluing = cell.adjacentGluing(face)
            corners = {vertex(cell, j): gluing[j] for j in other(face)}
            boundary[frozenset(corners)] = peer, gluing[face], corners
    for index in parents:
        cell = tri.tetrahedron(index)
        for face in range(4):
            if cell.adjacentTetrahedron(face) is not None:
                cell.unjoin(face)
    interior = {}
    chart = [(p, q, u, left), (p, q, left, g), (p, q, g, right), (p, q, right, u)]
    for index, vertices in zip(parents, chart):
        for face in range(4):
            labels = [vertices[j] for j in other(face)]
            key = frozenset(labels)
            if key in boundary:
                peer, opposite, corners = boundary.pop(key)
            elif key in interior:
                peer, opposite, corners = interior.pop(key)
            else:
                interior[key] = index, face, dict(zip(labels, other(face)))
                continue
            perm = [opposite if j == face else corners[vertices[j]] for j in range(4)]
            tri.tetrahedron(index).join(face, tri.tetrahedron(peer), R.Perm4(*perm))
    assert not boundary and not interior and tri.isValid()
    return parents[0], parents[2]


def lookup(tri, width, station, pole, endpoints):
    """Find U–station–G in this pole link, with one actual intervening radial edge."""
    material = vertex(tri.tetrahedron(station), 3)
    sides = [{}, {}]
    for row in range(4):
        index = row * width + station
        tet = tri.tetrahedron(index)
        labels = {vertex(tet, j) for j in other(1)}
        for side, endpoint in enumerate(endpoints):
            if labels == {pole, material, endpoint}:
                corner = next(j for j in other(1) if vertex(tet, j) == pole)
                direction = tet.edge(corner, 3).index()
                sides[side][direction] = index, 1
    common = sides[0].keys() & sides[1].keys()
    if common:
        direction = min(common)
        return [flags[direction] for flags in sides]
    return None


def write(tri, width, gap, stations):
    source, target = exchange(tri, width, gap)
    p, q, u = [vertex(tri.tetrahedron(source), j) for j in (0, 1, 2)]
    g = vertex(tri.tetrahedron(target), 2)
    paths = [lookup(tri, width, h, pole, (u, g)) for h, pole in zip(stations, (p, q))]
    assert all(paths)
    return write_gates(tri, (source, (0, 1, 2, 3)), (target, (0, 1, 2, 3)), paths)


def write_gates(tri, source, target, paths):
    """Write two simple link paths through the specified actual gates."""
    sk, sr = source
    tk, tr = target
    first = insert_pillow(tri, (sk, sr[3], sr[:3]), (tk, tr[3], tr[:3]))
    wings = []
    for index in (first, first + 1):
        tet = tri.tetrahedron(index)
        labels = [vertex(tet, j) for j in range(4)]
        poles_and_ends = [vertex(tri.tetrahedron(k), c)
                          for k, c in ((sk, sr[0]), (sk, sr[1]), (sk, sr[2]), (tk, tr[2]))]
        wings.append((index, [labels.index(label) for label in poles_and_ends]))

    midpoints = []
    for side, flags in enumerate(paths):
        tet = tri.tetrahedron(first)
        corners = wings[0][1]
        pole, opposite = corners[side], corners[1 - side]
        joins, radial = link_edges(tri, vertex(tet, pole))
        path = [tri.tetrahedron(k).triangle(f).index() for k, f in flags]
        points = [tet.edge(pole, corners[2]).index()]
        for face in path:
            a, b = joins[face][0][3]
            assert points[-1] in (a, b)
            points.append(b if points[-1] == a else a)
        assert points[-1] == tet.edge(pole, corners[3]).index()
        bridge = split_vertex(tri, joins, radial, points, path + [tet.triangle(opposite).index()],
                              first, first + 1)
        midpoints.append((bridge[0], 1))

    returns = []
    for index, (pc, qc, uc, gc) in wings:
        tet = tri.tetrahedron(index)
        edge = tet.edge(pc, qc)
        _, _, copies = subdivide_ear(tri, edge.index(), vertex(tet, pc), vertex(tet, qc), edge.degree())
        returns.extend(((index, [uc, gc, pc, qc]), (copies[index], [uc, gc, qc, pc])))

    # The closing edge G–U is the last panel in each strip.
    middle_faces = [(start + len(path), 0, (3, 2, 1))
                    for (start, _), path in zip(midpoints, paths)]
    insert_pillow(tri, *middle_faces)
    daughters = {}
    for index, roles in returns:
        edge = tri.tetrahedron(index).edge(*roles[:2]).index()
        daughters.setdefault(edge, []).append((index, roles))
    assert sorted(map(len, daughters.values())) == [2, 2]
    for pair in daughters.values():
        fold_wings(tri, pair)
    assert tri.isValid() and tri.isClosed() and tri.isOrientable()
    return midpoints


def sweep(count, seed, recognise=False, ranks=()):
    width = 4 * count + 2
    tri = polygon_stock(width)
    pending = set(range(3 * count, 4 * count))
    rng = random.Random(seed)
    receipts = []
    choices = []
    for step in range(count):
        gap, pivot = 3 * step, 3 * step + 2
        p, q, u, g, _, _ = free_gap(tri, width, gap)
        pools = [sorted(j for j in pending if lookup(tri, width, j, pole, (u, g)))
                 for pole in (p, q)]
        assert set(pools[0]) | set(pools[1]) == pending
        assert all(lookup(tri, width, pivot, pole, (u, g)) for pole in (p, q))
        side = int(len(pools[1]) >= len(pools[0]))
        choices.append(len(pools[side]))
        target = pools[side][ranks[step]] if step < len(ranks) else rng.choice(pools[side])
        stations = (target, pivot) if side == 0 else (pivot, target)
        mids = write(tri, width, gap, stations)
        receipts.append([(stations[0], 3), *mids, (stations[1], 3)])
        pending.remove(target)
        assert all(free_gap(tri, width, 3 * j) for j in range(step + 1, count))
    assert tri.size() == 54 * count + 8
    # Historical corner flags only check the receipts. They do not decode their order.
    edges = {frozenset(vertex(tri.tetrahedron(em.simplex().index()), em.vertices()[j])
                       for j in (0, 1)) for e in tri.edges() for em in [e.embedding(0)]}
    seen = set()
    for flags in receipts:
        path = [vertex(tri.tetrahedron(k), c) for k, c in flags]
        assert len(set(path)) == 4 and seen.isdisjoint(path)
        seen.update(path)
        assert all(frozenset(pair) in edges for pair in zip(path, path[1:]))
    if recognise:
        assert tri.isSphere()
    return tri, choices


def unmarked_fibres(count):
    """Replay legal choices and quotient the leaves by Regina isomorphism."""
    signatures = Counter()
    pending = [()]
    while pending:
        ranks = pending.pop()
        tri, choices = sweep(count, 0, ranks=ranks)
        if len(ranks) == count:
            signatures[tri.isoSig()] += 1
        else:
            pending.extend(ranks + (i,) for i in range(choices[len(ranks)]))
    return Counter(signatures.values())


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--size', type=int, default=12)
    parser.add_argument('--samples', type=int, default=3)
    parser.add_argument('--recognise', action='store_true')
    parser.add_argument('--fibres', action='store_true', help='exhaustively count unmarked multiplicities')
    args = parser.parse_args()
    assert args.size >= 1 and args.samples >= 1
    if args.fibres:
        print(dict(sorted(unmarked_fibres(args.size).items())))
        raise SystemExit(0)
    for seed in range(args.samples):
        sphere, choices = sweep(args.size, seed, args.recognise)
        print(f'{sphere.size()} tetrahedra, {args.size} disjoint receipts, branching {choices}')
