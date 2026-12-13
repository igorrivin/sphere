"""Delay native PF fusions, recording available face pairs and the terminal PF links."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import permutations

from verify_boundary_wall_fusion_with_future_guard import split_along_link_bigon
from verify_two_pool_coned_cut_handlebody import (
    R, attach_primitive_handle, build, merge_front, short_white_rim,
)


def point(t, ref):
    i, corner = ref
    return t.tetrahedron(i).vertex(corner).index()


def face(t, ref):
    i, opposite = ref
    return t.tetrahedron(i).triangle(opposite)


def edge(t, ref):
    i, a, b = ref
    return t.tetrahedron(i).edge(a, b)


def frustum_refs(t, records):
    facets, corners = records[:2]
    target = [point(t, corners[z]) for z in ("F", "P")]
    axes = []
    for tet_id, opposite in facets[:2]:
        tet = t.tetrahedron(tet_id)
        ends = [next(k for k in range(4) if k != opposite and tet.vertex(k).index() == v)
                for v in target]
        axes.append(tet.edge(*ends).index())
    return target, axes


def wf_refs(t, true_face, w, f):
    refs = []
    for em in true_face.embeddings():
        tet, perm = em.simplex(), em.vertices()
        corners = {tet.vertex(perm[j]).index(): perm[j] for j in range(3)}
        refs.append((tet.index(), corners[w], corners[f]))
    return refs


def cyclic_faces(axis):
    return [em.simplex().triangle(em.vertices()[3]).index() for em in axis.embeddings()]


@dataclass(frozen=True, order=True)
class Join:
    distance: int
    corners: tuple
    left: int
    right: int


def allowed_joins(t, target, axes):
    f, p = target
    by_rays = defaultdict(lambda: [[], []])
    for facet in t.triangles():
        corners = [facet.vertex(j).index() for j in range(3)]
        if corners.count(f) != 1 or corners.count(p) != 1:
            continue
        a, b = corners.index(f), corners.index(p)
        other = 3 - a - b
        axis = facet.edge(other).index()
        if axis in axes:
            key = corners[other], facet.edge(a).index(), facet.edge(b).index()
            by_rays[key][axes.index(axis)].append(facet.index())
    choices = []
    for key, (lhs, rhs) in by_rays.items():
        if not lhs or not rhs:
            continue
        wf = t.edge(key[2])
        slots = cyclic_faces(wf)
        for a in lhs:
            for b in rhs:
                d = abs(slots.index(a) - slots.index(b))
                if not wf.isBoundary():
                    d = min(d, len(slots) - d)
                choices.append(Join(d, key, a, b))
    return sorted(choices)


def fuse(t, choice):
    banks = [t.triangle(z).embedding(0) for z in (choice.left, choice.right)]
    bridge = split_along_link_bigon(t, choice.corners[0], banks, require_valid=False)
    assert bridge.degree() == 2 and t.move20(bridge) and t.isValid()


def locate_front(t, rays, leaf):
    candidates = []
    for l in rays[leaf - 1]:
        for r in rays[leaf]:
            if point(t, l[:2]) != point(t, r[:2]):
                continue
            first, last = edge(t, l), edge(t, r)
            if first.isBoundary() and last.isBoundary() and first != last:
                candidates.append((len(short_white_rim(t, l, r)), l, r))
    return min(candidates) if candidates else None


def start(order):
    t, guards, records = build(order, compression_data=True)
    f = point(t, records[1][1]["F"])
    initial = t.edge(guards[0][1])
    w, = {initial.vertex(j).index() for j in range(2)} - {f}
    rays = {j: wf_refs(t, t.triangle(fid), w, f) for j, (fid, _) in guards.items()}
    witnesses = {}
    for j, (facets, _, marker) in records.items():
        witnesses[f"Y{j}"] = marker["Y"]
        for k, em in enumerate(face(t, facets[1]).embeddings()):
            witnesses[f"X{j}{'ab'[k]}"] = em.simplex().index(), em.face()
    return t, records, rays, witnesses


def axis_data(t, rec, witnesses):
    f, p = (point(t, rec[1][z]) for z in ("F", "P"))
    marker = defaultdict(list)
    for key, ref in witnesses.items():
        marker[face(t, ref).index()].append(key)
    data = []
    for axis in t.edges():
        if {axis.vertex(j).index() for j in range(2)} != {f, p}:
            continue
        slots = cyclic_faces(axis)
        names = [name for slot in slots for name in marker[slot]]
        data.append((axis.degree(), names))
    return data


def explore(order, *, branch=False):
    """Yield native endpoints of the shortest-span rule or of every direct choice."""
    t, records, rays, witnesses = start(order)
    g = len(order)

    def descend(current, j, trace):
        if j > g:
            assert current.isValid() and current.boundaryComponent(0).eulerChar() == 2
            yield current, trace, axis_data(current, records[g], witnesses)
            return
        target, axes = frustum_refs(current, records[j])
        if axes[0] == axes[1]:
            choices = [None]
        else:
            choices = allowed_joins(current, target, axes)
            if not choices:
                yield None, trace, f"no joint directions before {j}"
                return
        count = len(choices) if choices[0] is not None else 0
        for choice in choices if branch else choices[:1]:
            work = R.Triangulation3(current) if branch else current
            if choice is not None:
                fuse(work, choice)
            attach_primitive_handle(work, records[j])
            flanks = locate_front(work, rays, j)
            if flanks is None:
                yield None, trace, f"no common outer W at {j}"
                continue
            _, left, right = flanks
            rim = merge_front(work, left, right)
            item = (count, choice.distance if choice else 0, rim)
            yield from descend(work, j + 1, trace + [item])
    yield from descend(t, 1, [])


def census(max_g, branch):
    for g in range(1, max_g + 1):
        by_fusions = defaultdict(set)
        failures = Counter()
        verified = set()
        number_inputs = number_working = number_outputs = 0
        for order in permutations(range(1, g + 1)):
            number_inputs += 1
            succeeded = False
            for result, trace, data in explore(order, branch=branch):
                if result is None:
                    failures[data] += 1
                    continue
                succeeded = True
                number_outputs += 1
                key = result.isoSig()
                if key not in verified:
                    assert result.isBall()
                    verified.add(key)
                by_fusions[sum(count > 0 for count, _, _ in trace)].add(key)
            number_working += succeeded
        print(g, number_inputs, number_working, number_outputs, len(verified),
              [len(by_fusions[i]) for i in range(g)], dict(failures), flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("order", nargs="*", type=int, default=[2, 4, 1, 3])
    parser.add_argument("--census", type=int, metavar="MAX_GENUS")
    parser.add_argument("--all-joins", action="store_true")
    args = parser.parse_args()
    if args.census:
        census(args.census, args.all_joins)
        return
    if sorted(args.order) != list(range(1, len(args.order) + 1)):
        parser.error("order must be a permutation of 1 through its length")
    for result, trace, detail in explore(args.order, branch=args.all_joins):
        print("choices, span and rim", trace)
        if result is None:
            print(detail)
        else:
            print("PF degrees and witnesses", detail)
            print("tetrahedra", result.size(), "ball", result.isBall())


if __name__ == "__main__":
    main()
