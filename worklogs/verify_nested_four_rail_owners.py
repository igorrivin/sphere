"""Prepare a nested bank of indexed four-face markers and check both physical daughters."""

from argparse import ArgumentParser
from collections import defaultdict

from verify_arbitrary_length_pole_routes import R, certify_port, edge, oriented, splice, table
from verify_single_cone_slit import insert_cone
from verify_two_stationary_directions import PANELS, at, fan_lookup, polygon_stock, reorder, seed


def charts(tri, roles, tail, owners):
    x, h, u = [at(tri, z) for z in roles[:3]]
    faces = fan_lookup(tri, x)
    axis = edge(tri, tail, 0, 1)
    result = []
    for idx, owner in enumerate(owners):
        d = at(tri, owner)
        for middle in faces[d, u]:
            if edge(tri, middle, 0, 2) != axis:
                continue
            for first in faces[h, d]:
                if edge(tri, first, 0, 2) != edge(tri, middle, 0, 1):
                    continue
                for mate in faces[h, d]:
                    if (edge(tri, mate, 0, 1) == edge(tri, first, 0, 1)
                            or edge(tri, mate, 0, 2) == edge(tri, first, 0, 2)
                            or edge(tri, mate, 1, 2) != edge(tri, first, 1, 2)):
                        continue
                    result.append((idx, [reorder(mate, (0, 2, 1)), first, middle, tail]))
    return result


def owner_faces(tri, ports):
    fingers = defaultdict(set)
    for idx, port in ports:
        k, f, _ = port[2]
        fingers[idx].add(tri.tetrahedron(k).triangle(f).index())
    return fingers


def write(tri, port):
    assert certify_port(tri, PANELS, port) == 1
    k, f, cs = port[-1]
    tet = tri.tetrahedron(k)
    gluing = tet.adjacentGluing(f)
    peer = tet.adjacentTetrahedron(f).index(), gluing[f], [gluing[c] for c in cs]
    center = insert_cone(tri, PANELS, port)
    return center, (port[-1], peer)


def insert_targets(tri, port, width, coupled=False):
    if coupled:
        n = max(width + 1, 3)
        donor = polygon_stock(n)
        x, u, d, h = [at(donor, f) for f in ((0, 0), (0, 2), (0, 3), (3*n, 0))]
        faces = table(donor)
        def lookup(ids):
            face, = faces[frozenset(ids)]
            return oriented(face, ids)
        off = splice(tri, port[1:3], donor, [lookup((x, h, d)), lookup((x, d, u))])
        return [(off + j, 1, [0, 2, 3]) for j in range(1, n)]
    host_seam = reorder(port[2], (0, 2, 1))
    if width:
        donor = polygon_stock(width + 1)
        ids = [at(donor, f) for f in ((0, 0), (0, 2), (0, 3))]
        face, = table(donor)[frozenset(ids)]
        donor_seam = oriented(face, ids)
        targets = [(j, 1, [0, 2, 3]) for j in range(1, width + 1)]
    else:
        donor = R.Triangulation3()
        a, b = donor.newTetrahedron(), donor.newTetrahedron()
        for f in range(4):
            a.join(f, b, R.Perm4())
        donor_seam = (0, 3, [0, 1, 2])
        targets = [(0, 2, [0, 1, 3])]
    off = splice(tri, [host_seam], donor, [donor_seam])
    return [(off + k, f, cs) for k, f, cs in targets]


def prepare(count, width, coupled=False):
    tri, roles, _ = seed(4)
    owners = [roles[3]]
    tail = (2, 1, [0, 2, 3])
    for idx in range(1, count + 1):
        for owner, port in charts(tri, roles, tail, owners):
            if owner != idx - 1:
                continue
            work = R.Triangulation3(tri)
            center, daughters = write(work, port)
            new_owners = [*owners, center]
            for daughter in daughters:
                ports = charts(work, roles, daughter, new_owners)
                actual = owner_faces(work, ports)
                if all(len(actual[j]) >= 2 for j in range(1, idx)) and actual[idx] and actual[0]:
                    marker = next(p for j, p in ports if j == idx)
                    break
            else:
                continue
            break
        else:
            raise AssertionError('The long shore must retain all the registered wings')
        tri, owners = work, new_owners
        targets = insert_targets(tri, marker, width if idx == count else 0, coupled)
        tail = targets[0]
        active = owner_faces(tri, charts(tri, roles, tail, owners))
        assert all(len(active[j]) == 2 for j in range(1, idx + 1))
    intermediate_donor = 12 if coupled else 2
    assert tri.size() == 20 + 8*count + intermediate_donor*(count - 1) + 4*(width + 1)
    return tri, roles, owners, targets


def verify(count, width):
    assert width >= 2 and count >= 1
    tri, roles, owners, targets = prepare(count, width)
    for tail in targets:
        ports = charts(tri, roles, tail, owners)
        used = set()
        for owner, port in ports:
            if not owner:
                continue
            k, f, _ = port[2]
            key = owner, tri.tetrahedron(k).triangle(f).index()
            if key in used:
                continue
            used.add(key)
            work = R.Triangulation3(tri)
            center, daughters = write(work, port)
            new_owners = [*owners, center]
            sets = [set(owner_faces(work, charts(work, roles, d, new_owners))) for d in daughters]
            complete = set(range(count + 2))
            suffix = set(range(owner, count + 2))
            assert {frozenset(s) for s in sets} == {frozenset(complete), frozenset(suffix)}
        assert len(used) == 2*count
    size = tri.size()
    tri.simplify()
    assert tri.isSphere()
    return count, width, size, 2*count*width


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--owners', type=int, default=8)
    parser.add_argument('--width', type=int, default=5)
    args = parser.parse_args()
    print(verify(args.owners, args.width))
