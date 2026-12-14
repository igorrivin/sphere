"""Check two independent four-triangle disks from each numerical station."""

from argparse import ArgumentParser
from random import Random

from verify_arbitrary_length_pole_routes import R, certify_port, edge
from verify_padded_crossing_receiver_pairs import insert_pillow
from verify_single_cone_slit import insert_cone
from verify_stationary_suspended_port import at, fan_lookup, polygon_stock
from verify_two_stationary_directions import reorder


WRITE = ('YDH', 'XHD', 'XDU', 'UDT')
BACKUP = ('UDT', 'DUC', 'DCH', 'HCX')


def prepare(width):
    tri = polygon_stock(width)
    roles = [(0, 3), (3 * width, 0), (0, 0), (0, 2), (1, 3)]

    def mouths():
        x, h, d, u, b = (at(tri, flag) for flag in roles)
        faces = fan_lookup(tri, x)
        return faces[h, d], faces[d, u], faces[h, b]

    hd, _, hb = mouths()
    insert_pillow(tri, hd[0], hb[0])
    hd, du, _ = mouths()
    insert_pillow(tri, reorder(hd[0], (0, 2, 1)), du[0])
    hd, _, _ = mouths()
    rails = {edge(tri, f, 0, 1): f for f in hd}
    assert len(rails) == 2
    origins = sorted(rails, key=lambda e: sum(edge(tri, f, 0, 1) == e for f in hd))
    return tri, roles[:4], [rails[e] for e in origins]


def write_port(tri, roles, rails, i):
    x, h, d, u = (at(tri, f) for f in roles)
    faces = fan_lookup(tri, x)
    primary, secondary = [edge(tri, f, 0, 1) for f in rails]
    tail = i, 1, [2, 0, 3]
    for middle in faces[d, u]:
        if edge(tri, middle, 1, 2) != edge(tri, tail, 0, 1):
            continue
        for first in faces[h, d]:
            if edge(tri, first, 0, 2) != edge(tri, middle, 0, 1) or edge(tri, first, 0, 1) != primary:
                continue
            for other in faces[h, d]:
                if (edge(tri, other, 0, 1) == secondary
                    and edge(tri, other, 1, 2) == edge(tri, first, 1, 2)
                    and edge(tri, other, 0, 2) != edge(tri, first, 0, 2)):
                    return [reorder(other, (0, 2, 1)), first, middle, tail]
    raise AssertionError(f'No initial four-face write at numerical station {i}')


def alternatives(tri, roles, i, centre):
    x, h, d, u = (at(tri, f) for f in roles)
    c = at(tri, centre)
    df, hf = fan_lookup(tri, d), fan_lookup(tri, h)
    tail = i, 1, [2, 0, 3]
    result = {}
    for dc in df[u, c]:
        if edge(tri, dc, 0, 1) != edge(tri, tail, 0, 1):
            continue
        for dch in df[c, h]:
            if edge(tri, dch, 0, 1) != edge(tri, dc, 0, 2):
                continue
            for hx in hf[c, x]:
                disk = [tail, dc, dch, hx]
                if edge(tri, hx, 0, 1) == edge(tri, dch, 1, 2):
                    assert certify_port(tri, BACKUP, disk) == 0
                    result[edge(tri, hx, 0, 2)] = disk
    return result


def remove_primary(tri, primary, secondary):
    """Flip in a copy, then recertify the secondary disk with its original face orientations."""
    cut = R.Triangulation3(tri)
    for cell in cut.tetrahedra():
        cell.setDescription(str(cell.index()))
    k, f, _ = primary[-1]
    face = cut.tetrahedron(k).triangle(f)
    if not cut.hasPachner(face):
        return False
    removed = {em.simplex().index() for em in face.embeddings()}
    old = []
    for k, f, cs in secondary:
        cell = cut.tetrahedron(k)
        if k not in removed:
            old.append((cell.description(), f, cs))
        else:
            p = cell.adjacentGluing(f)
            other = cell.adjacentTetrahedron(f)
            assert other.index() not in removed
            old.append((other.description(), p[f], [p[c] for c in cs]))
    assert cut.pachner(face)
    new = {cell.description(): cell.index() for cell in cut.tetrahedra()}
    assert certify_port(cut, BACKUP, [(new[s], f, cs) for s, f, cs in old]) == 0
    return True


def verify(width, seed, recognise):
    assert width >= 4
    tri, roles, rails = prepare(width)
    available = set(range(1, width))
    order = sorted(available)
    Random(seed).shuffle(order)
    owners = {}
    flips = 0
    for i in order[:-1]:
        port = write_port(tri, roles, rails, i)
        assert certify_port(tri, WRITE, port) == 1
        group = {j for j in available if tri.tetrahedron(j).edge(0, 2).index() == edge(tri, port[-1], 0, 1)}
        centre = insert_cone(tri, WRITE, port)
        available.remove(i)
        for j in group - {i}:
            owners[j] = centre
        axes = [edge(tri, r, 0, 1) for r in rails]
        checked = set()
        for j in sorted(available):
            disks = alternatives(tri, roles, j, owners[j])
            assert set(disks) == set(axes)
            if owners[j] not in checked:
                flips += remove_primary(tri, disks[axes[0]], disks[axes[1]])
                checked.add(owners[j])
    assert flips and tri.size() == 4 * width + 4 + 8 * (width - 2)
    if recognise:
        tri.simplify()
        assert tri.isSphere()
    return flips


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--width', type=int, default=13)
    parser.add_argument('--seed', type=int, default=21)
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    flips = verify(args.width, args.seed, args.recognise)
    print(f'Both true rails reached after every write; {flips} native primary removals retained the secondary disk.')
