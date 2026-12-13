"""Write a matching of two numbered banks in S^3, retaining both cones on each routing disk."""

from argparse import ArgumentParser
from collections import defaultdict, deque
from dataclasses import dataclass

from verify_guard_binding_forest import make_star
from verify_loop_rail_and_fusion_filler import intrinsic_disk
from verify_padded_crossing_receiver_pairs import edge
from verify_two_writes_in_a_cyclic_receiver import (
    R, face_number, fold_bigon, reflect_quadrilateral, require, vertex,
)


@dataclass
class History:
    tri: object
    guard: list
    rail: tuple
    lengths: list
    peak_width: int
    clock: list
    source_halves: set
    target_halves: set
    cone_cells: set
    cap_cells: set


def numerical_flags(tri, guard, rail):
    """Choose one finite-colour occurrence per slot of the original rooted rail."""
    tips = {tri.tetrahedron(ear[0]).vertex(3).index(): j for j, ear in enumerate(guard)}
    c, ends = rail
    flags = {}
    for em in tri.tetrahedron(c).edge(*ends).embeddings():
        k = em.vertices()[2]
        cell = em.simplex()
        slot = tips.get(cell.vertex(k).index())
        if slot is not None:
            flags.setdefault(slot, (cell.index(), k))
    return [flags[i] for i in range(len(guard))]


def read_clock(tri, rail, flags, origin, next_flag):
    c, ends = rail
    order = []
    for em in tri.tetrahedron(c).edge(*ends).embeddings():
        key = em.simplex().index(), em.vertices()[2]
        if key in flags:
            order.append(key)
    require(len(order) == len(flags) and set(order) == flags, 'Numerical rail occurrences')
    i = order.index(origin)
    order = order[i:] + order[:i]
    if order[1] != next_flag:
        order = order[:1] + order[:0:-1]
    require(order[1] == next_flag, 'Rooted numerical rail orientation')
    return order


def bridge_hubs(tri, pole, wing, centres):
    """Index triangles on the same two true radii by their third true edge."""
    groups = defaultdict(dict)
    for face in tri.triangles():
        vertices = [face.vertex(i).index() for i in range(3)]
        if pole not in vertices or wing not in vertices or len(set(vertices)) != 3:
            continue
        centre, = set(vertices) - {pole, wing}
        if centre not in centres:
            continue
        em = face.embedding(0)
        p = em.vertices()
        flag = em.simplex().index(), p[3], tuple(p[vertices.index(v)] for v in (pole, wing, centre))
        radii = edge(tri, flag, 0, 2), edge(tri, flag, 1, 2)
        groups[radii][edge(tri, flag, 0, 1)] = flag
    return [hub for hub in groups.values() if len(hub) >= 2]


def shortest_strip(tri, gates, hubs):
    start, finish = (edge(tri, f, 0, 2) for f in gates)
    incident = defaultdict(list)
    for i, hub in enumerate(hubs):
        for rail in hub:
            incident[rail].append(i)
    parent = {start: None}
    queue = deque([start])
    visited_hubs = set()
    while queue and finish not in parent:
        rail = queue.popleft()
        for i in incident[rail]:
            if i in visited_hubs:
                continue
            visited_hubs.add(i)
            for dest, flag in hubs[i].items():
                if dest not in parent:
                    parent[dest] = rail, hubs[i][rail], flag
                    queue.append(dest)
    require(finish in parent, 'The selected gates admit a bridge strip')
    pairs = []
    while finish != start:
        finish, left, right = parent[finish]
        pairs.append((left, right))
    pairs.reverse()
    return pairs


def build_history(matching, source_order=None, verbose=False):
    """Build one feasible history. Each entry of matching is indexed by its source."""
    m = len(matching)
    source_order = list(range(m)) if source_order is None else list(source_order)
    require(m >= 1 and sorted(matching) == sorted(source_order) == list(range(m)), 'Two permutations')
    tri, guard, targets, resets, _, _, rail = make_star(m)
    require(tri.size() == 1453*m + 294, 'Prepared socket stock size')
    dock = numerical_flags(tri, guard, rail)
    covered = set()
    cones = set()
    caps = set()
    lengths = []
    peak_width = 0
    for source in source_order:
        target = matching[source]
        gates = [(c, 3, (0, 1, 2)) for c in (guard[m+source][0], targets[target][0])]
        pole, end, wing = (vertex(tri, gates[0], j) for j in range(3))
        require([pole, end, wing] == [vertex(tri, gates[1], j) for j in range(3)], 'Common gate vertices')
        require(edge(tri, gates[0], 1, 2) == edge(tri, gates[1], 1, 2), 'Common opposite rail')
        centres = {tri.tetrahedron(guard[i][0]).vertex(3).index() for i in covered}
        centres.update(tri.tetrahedron(c).vertex(3).index() for c in cones)
        hubs = bridge_hubs(tri, pole, wing, centres)
        width = max((len(hub) for hub in hubs), default=0)
        peak_width = max(peak_width, width)
        route = shortest_strip(tri, gates, hubs)
        faces = [face_number(tri, f) for f in gates]
        faces.extend(face_number(tri, f) for pair in route for f in pair)
        require(len(set(faces)) == len(faces), 'Distinct strip triangles')
        intrinsic_disk(tri, faces, [edge(tri, f, 0, 1) for f in gates])
        start = tri.size()
        fold_bigon(tri, faces, pole, end)
        shell = len(faces) + 2
        require(tri.size() == start + 2*shell, 'Two complete shells')
        cones.update(range(start, tri.size()))
        for shore in (start, start + shell):
            caps.update((shore + shell - 2, shore + shell - 1))
        outer, middle, inner = resets[target]
        require(len({vertex(tri, f, 1) for f in outer}) == 2, 'Outer reset straddles both wing copies')
        reflect_quadrilateral(tri, [outer])
        for pair in (middle, inner):
            fold_bigon(tri, [face_number(tri, f) for f in pair], vertex(tri, pair[0], 0), vertex(tri, pair[0], 1))
        require(tri.size() == start + 24 + 4*len(route), 'Exact crossing cost')
        covered.add(target)
        lengths.append(len(route))
        if verbose:
            print(f'Source {source} to {target}, {len(route)} bridges, largest available hub {width}', flush=True)
    require(tri.size() == 1477*m + 294 + 4*sum(lengths), 'Total size')
    clock = read_clock(tri, rail, set(dock), *dock[:2])
    require(clock == dock, 'The final rail orders the original slots')
    return History(tri, guard, rail, lengths, peak_width, clock,
                   {c for pair in guard[m:] for c in pair}, {c for pair in targets for c in pair}, cones, caps)


if __name__ == '__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('--matching', nargs='+', type=int, default=[1, 4, 0, 6, 3, 7, 2, 5])
    p.add_argument('--source-order', nargs='+', type=int)
    p.add_argument('--recognise', action='store_true')
    a = p.parse_args()
    h = build_history(a.matching, a.source_order, verbose=True)
    print(f'{h.tri.size()} tetrahedra, {sum(h.lengths)} bridges, maximum observed hub size {h.peak_width}', flush=True)
    if a.recognise:
        small = R.Triangulation3(h.tri)
        small.simplify()
        require(small.isSphere(), 'Regina recognises the resulting 3-sphere')
        print('Sphere recognised')
