"""Assemble connected two-site packets before the pole fold and check both exceptional links."""
from argparse import ArgumentParser
from dataclasses import dataclass
from itertools import permutations

from verify_comparison_drill_with_an_ordered_y_port import read_face
from verify_local_y_finger_and_bigon import folded_fixture
from verify_relative_components_of_the_ordered_tunnel import cut_interfaces, site_coordinates
from verify_sphere_after_refilling_an_ordered_comparison_tunnel import fill_tube
from verify_two_pool_coned_cut_handlebody import R


@dataclass
class Station:
    triangulation: object
    ports: dict
    annulus: tuple
    daughters: tuple
    disk: tuple


def make_packet(*, refill=False):
    """Produce the connected pre-fold tile and the old annulus and pole-edge occurrences."""
    result = []

    def capture(tri, data, disk):
        tile, ports, local = cut_interfaces(tri)
        disk_faces = []
        for saved in disk:
            em = next(e for e in read_face(tri, saved).embeddings() if e.simplex().index() in local)
            disk_faces.append((local[em.simplex().index()].index(), em.face()))
        if refill:
            first = tile.size()
            fill_tube(tile, data["annulus"])
            for i in range(first, tile.size()):
                tile.tetrahedron(i).setDescription(f"tube:{i - first}")
        names = {tc.description(): tc.index() for tc in tile.tetrahedra()}
        annulus = tuple((names[n], k) for n, k in data["annulus"])
        daughters = []
        for banks in data["pb"]:
            n, a, b = next(occ for occ in banks if occ[0] in names)
            daughters.append((names[n], a, b))
        result.append(Station(tile, ports, annulus, tuple(daughters), tuple(disk_faces)))

    folded_fixture(before_fold=capture)
    return result[0]


def assemble_unfolded(order, packet=None):
    """Return the triangulation and maps from each odd site and local tet number to its copy."""
    if packet is None:
        packet = make_packet()
    n = len(order)
    if n < 2 or n % 2 or sorted(order) != list(range(1, n + 1)):
        raise ValueError("order must be a permutation of 1 through an even number")
    source, coordinates = site_coordinates(order)
    original_index = {v: k for k, v in coordinates.items()}
    result = R.Triangulation3()
    ports, copies = {}, {}
    tile = packet.triangulation
    for site in range(1, n, 2):
        local = [result.newTetrahedron() for _ in range(tile.size())]
        copies[site] = local
        for te in tile.tetrahedra():
            i = te.index()
            local[i].setDescription(f"b{site}:{te.description()}")
            for f in range(4):
                other = te.adjacentTetrahedron(f)
                if other is not None and (i, f) < (other.index(), te.adjacentFacet(f)):
                    local[i].join(f, local[other.index()], te.adjacentGluing(f))
        for (key, f), (i, translate) in packet.ports.items():
            source_key = (site + key[0] - 1, *key[1:])
            ports[original_index[source_key], f] = local[i], translate
    for i, key in coordinates.items():
        if key[0] == "root":
            root = result.newTetrahedron()
            root.setDescription(f"root:{key[1]}")
            for j in range(4):
                ports[i, j] = root, R.Perm4()
    for (i, f), (a, u) in ports.items():
        old = source.tetrahedron(i)
        other = old.adjacentTetrahedron(f)
        if other is None:
            continue
        j, h = other.index(), old.adjacentFacet(f)
        if (i, f) < (j, h):
            b, v = ports[j, h]
            a.join(u[f], b, v * old.adjacentGluing(f) * u.inverse())
    return result, copies


def ribbon_genus(order):
    n = len(order)
    prev = {v: order[i - 1] for i, v in enumerate(order)}
    missing = set(order)
    cycles = 0
    while missing:
        k = next(iter(missing))
        while k in missing:
            missing.remove(k)
            j = prev[k]
            k = j + 1 if j % 2 else j - 1
        cycles += 1
    return (n // 2 + 1 - cycles) // 2


def check(order, packet):
    t, copies = assemble_unfolded(order, packet)
    g = ribbon_genus(order)
    # On a negative Y port the P and B corners of the old uncut face are 3 and 1.
    # Track them through the original-to-replacement corner permutation.
    directions = {}
    sectors = {}
    occurrence = {}
    disk_faces = set()
    for site, cells in copies.items():
        for j, cell in enumerate(cells):
            occurrence[cell.index()] = (site, j)
        for member in (1, 2):
            i, translate = packet.ports[(member, -1, "Y", 1), 0]
            k = site + member - 1
            u, v = translate[3], translate[1]
            directions[k] = cells[i].edge(u, v).index()
            sectors[site, packet.triangulation.tetrahedron(i).edge(u, v).index()] = k
        actual_rim = {cells[i].edge(a, b).index() for i, a, b in packet.daughters}
        assert actual_rim == {directions[site], directions[site+1]}
        current_disk = {cells[i].triangle(f).index() for i, f in packet.disk}
        assert len(current_disk) == 4 and disk_faces.isdisjoint(current_disk)
        disk_faces.update(current_disk)
    prev = {v: order[i-1] for i, v in enumerate(order)}
    for k, v in prev.items():
        mate = v + 1 if v % 2 else v - 1
        assert directions[k] == directions[mate]
    assert len(set(directions.values())) == len(order)//2 + 1 - 2*g
    for eid in set(directions.values()):
        seen = []
        for em in t.edge(eid).embeddings():
            te, loc = em.simplex(), em.vertices()
            if te.triangle(loc[3]).index() not in disk_faces:
                continue
            site, j = occurrence[te.index()]
            local_edge = packet.triangulation.tetrahedron(j).edge(loc[0], loc[1]).index()
            seen.append(sectors[site, local_edge])
        expected = [seen[0]]
        for _ in range(1, len(seen)):
            k = prev[expected[-1]]
            expected.append(k + 1 if k % 2 else k - 1)
        assert sorted(seen) == sorted(k for k in order if directions[k] == eid)
        assert seen == expected or seen == [expected[0], *reversed(expected[1:])]
    assert t.isOrientable() and t.isConnected()
    assert not any(not e.isValid() for e in t.edges())
    if not g:
        assert t.isValid() and not t.isIdeal()
        return
    special = [v for v in t.vertices() if v.isIdeal() or not v.isValid()]
    assert sorted((v.linkEulerChar(), v.buildLink().countBoundaryComponents()) for v in special) == [
        (1 - 2*g, 1), (2 - 2*g, 0)]
    for v in special:
        link = v.buildLink()
        assert link.isConnected() and link.isOrientable() and link.isValid()
    pair = {v.index() for v in special}
    for cells in copies.values():
        for ti, a, b in packet.daughters:
            assert {cells[ti].vertex(k).index() for k in (a, b)} == pair


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--rank", type=int, default=3)
    parser.add_argument("--refill", action="store_true")
    args = parser.parse_args()
    packet = make_packet(refill=args.refill)
    odds = tuple(range(1, 2*args.rank, 2))
    successes = 0
    for even in permutations(range(2, 2*args.rank+1, 2)):
        order = odds + even
        check(order, packet)
        successes += ribbon_genus(order) == 0
    print(f"Checked all even orders at rank {args.rank}; {successes} with spherical pole link.")
