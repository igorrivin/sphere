"""Find true four-rim clock caps and read a numerical walk after discarding all cell labels."""

from argparse import ArgumentParser
from collections import defaultdict
from random import Random

from read_four_rail_clock import clock_orders, indexed_parent_trees
from verify_arbitrary_length_pole_routes import R, certify_port, edge
from verify_single_cone_slit import insert_cone
from verify_stationary_suspended_port import at, fan_lookup, panel_for, vertices
from verify_two_stationary_directions import PANELS, reorder, seed


# The first two corners of the new face follow the indicated rim edge backwards.
RIM = ((1, 0, 1), (0, 2, 0), (0, 0, 1), (2, 1, 2))


def candidate_writes(tri, roles, stations, parents):
    x, h, u, d = [at(tri, f) for f in roles]
    data_faces = fan_lookup(tri, x)
    material_parents = {at(tri, flag): number for number, flag in parents.items()}
    caps = defaultdict(list)
    for face in tri.triangles():
        names = set(vertices(face, 3))
        for z in names.intersection(material_parents):
            if len(names) != 3:
                continue
            a, b = sorted(names - {z})
            em = face.embedding(0)
            tet, f = em.simplex(), em.face()
            cs = {tet.vertex(c).index(): c for c in range(4) if c != f}
            axis = tet.edge(cs[a], cs[b]).index()
            caps[axis].append((material_parents[z], tet.index(), f, cs, z))
    choices = {i: [] for i in stations}
    for i in sorted(stations):
        for data in panel_for(tri, data_faces, h, d, u, i):
            first = data[0]
            for mate in data_faces[h, d]:
                if (edge(tri, mate, 0, 1) == edge(tri, first, 0, 1)
                    or edge(tri, mate, 0, 2) == edge(tri, first, 0, 2)
                    or edge(tri, mate, 1, 2) != edge(tri, first, 1, 2)):
                    continue
                disk = [reorder(mate, (0, 2, 1)), *data]
                if not parents:
                    choices[i].append((PANELS, disk, None))
                    continue
                for r, p, q in RIM:
                    k, _, cs = disk[r]
                    tet = tri.tetrahedron(k)
                    a, b = [tet.vertex(cs[j]).index() for j in (p, q)]
                    for parent, j, f, cc, z in caps[edge(tri, disk[r], p, q)]:
                        extra = (j, f, [cc[b], cc[a], cc[z]])
                        face = PANELS[r][q] + PANELS[r][p] + 'Z'
                        choices[i].append(((*PANELS, face), [*disk, extra], parent))
    return choices


def read_tree(tri, chosen, centres, parents):
    graph = {v.index(): set() for v in tri.vertices()}
    for e in tri.edges():
        a, b = vertices(e, 2)
        graph[a].add(b)
        graph[b].add(a)
    sites = [at(tri, (i, 3)) for i in chosen]
    nodes = [at(tri, f) for f in centres]
    assert len(set(nodes)) == len(nodes) and set(nodes).isdisjoint(sites)
    for i, node in enumerate(nodes):
        assert graph[node] & set(sites) == {sites[i]}
        expected = {nodes[j] for j, p in enumerate(parents) if p == i}
        if parents[i] is not None:
            expected.add(nodes[parents[i]])
        assert graph[node] & set(nodes) == expected


def run(width, length, seed_value, choose_parent, recognise):
    assert width >= max(8, length) and length >= 6
    rng = Random(seed_value)
    tri, roles, _ = seed(width + 1)
    remaining = set(range(1, width + 1))
    chosen, centres, parents, access = [], [], [], []
    for step in range(length):
        if choose_parent:
            # Fix the numerical birth order before looking at any ports.
            pool = {step + 1}
            allowed = dict(enumerate(centres))
        else:
            pool = remaining
            allowed = {step - 1: centres[-1]} if centres else {}
        options = candidate_writes(tri, roles, pool, allowed)
        live = sorted(i for i in pool if options[i])
        if not live:
            break
        i = live[0] if choose_parent else rng.choice(live)
        distinct_parents = sorted({p for _, _, p in options[i] if p is not None})
        if choose_parent and distinct_parents:
            p = rng.choice(distinct_parents)
            valid = [q for q in options[i] if q[2] == p]
        else:
            valid = options[i]
        polygon, flags, parent = rng.choice(valid)
        assert certify_port(tri, polygon, flags) == 1
        centre = insert_cone(tri, polygon, flags)
        chosen.append(i)
        centres.append(centre)
        parents.append(parent)
        access.append(len(distinct_parents) if choose_parent and step else len(live))
        remaining.remove(i)
        read_tree(tri, chosen, centres, parents)
    assert tri.size() == 4*(width + 1) + 4 + 8 + 10*(len(chosen) - 1)
    unlabelled = R.Triangulation3.fromIsoSig(tri.isoSig())
    if choose_parent and width >= len(chosen) + 2:
        edges = [tuple(sorted((chosen[i], chosen[p])))
                 for i, p in enumerate(parents) if p is not None]
        assert (tuple(sorted(chosen)), tuple(sorted(edges))) in indexed_parent_trees(unlabelled)
    elif not choose_parent:
        assert tuple(chosen) in clock_orders(unlabelled)
    if recognise:
        tri.simplify()
        assert tri.isSphere()
    return chosen, parents, access


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--width', type=int, default=24)
    parser.add_argument('--length', type=int, default=12)
    parser.add_argument('--seed', type=int, default=13)
    parser.add_argument('--parent-tree', action='store_true')
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    chosen, parents, access = run(args.width, args.length, args.seed,
                                  args.parent_tree, args.recognise)
    print(f'Realized {len(chosen)} of at most {args.length} writes.')
    print('Selected stations', chosen)
    print('Parent indices', parents)
    print('Distinct eligible parents' if args.parent_tree else 'Distinct eligible stations', access)
