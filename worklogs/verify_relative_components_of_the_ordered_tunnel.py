"""Cut the six station ports, then test literal face-table invariance under odd permutations."""
from collections import Counter, defaultdict
from itertools import permutations

from verify_two_pool_coned_cut_handlebody import R, build

FIXTURE_ORDER = (2, 4, 1, 3)


def site_coordinates(order):
    tri, _, records, roles = build(order, compression_data=True, material_roles=True)
    site_at = {}
    for site, (_, representatives, _) in records.items():
        tet, corner = representatives["C"]
        centre = tri.tetrahedron(tet).vertex(corner).index()
        tet, corner = representatives["P"]
        pole = tri.tetrahedron(tet).vertex(corner).index()
        site_at[centre] = site
        for edge in tri.edges():
            ends = {edge.vertex(i).index() for i in range(2)}
            if centre in ends and pole not in ends:
                for v in ends:
                    assert site_at.setdefault(v, site) == site
    keys = {}
    counters = Counter()
    for cell in tri.tetrahedra():
        i = cell.index()
        sites = {site_at[cell.vertex(j).index()] for j in range(4)
                 if cell.vertex(j).index() in site_at}
        kind, sign, bank, _ = roles[i]
        if not sites:
            keys[i] = ("root", sign)
            continue
        site, = sites
        stem = (site, sign, "X" if bank == "x" else "Y")
        if kind == "equator":
            part = counters[stem]
            counters[stem] += 1
        else:
            part = {"cap0": 3, "cap1": 4}[kind]
        keys[i] = (*stem, part)
    assert len(set(keys.values())) == len(keys)
    return tri, keys


def cut_interfaces(folded):
    """Restrict to the two sites while keeping the six original interface maps."""
    source, keys = site_coordinates(FIXTURE_ORDER)
    outside = {i for i, key in keys.items() if key[0] not in (1, 2)}
    kept = [cell for cell in folded.tetrahedra() if not cell.description().isdigit()
            or int(cell.description()) not in outside]
    patch = R.Triangulation3()
    local = {cell.index(): patch.newTetrahedron() for cell in kept}
    for cell in kept:
        local[cell.index()].setDescription(cell.description())
    ports = {}
    for cell in kept:
        i = cell.index()
        for j in range(4):
            adjacent = cell.adjacentTetrahedron(j)
            if adjacent is None:
                continue
            k = adjacent.index()
            h = cell.adjacentFacet(j)
            perm = cell.adjacentGluing(j)
            if k in local:
                if (i, j) < (k, h):
                    local[i].join(j, local[k], perm)
                continue
            old_outside = source.tetrahedron(int(adjacent.description()))
            old = old_outside.adjacentTetrahedron(h)
            facet = old_outside.adjacentFacet(h)
            change = perm.inverse() * old_outside.adjacentGluing(h).inverse()
            assert change[facet] == j
            ports[keys[old.index()], facet] = (local[i].index(), change)
    assert len(ports) == 6 and patch.isValid()
    return patch, ports, local


def extract(folded):
    """Use the four-site fixture immediately after its first local pole fold."""
    patch, ports, _ = cut_interfaces(folded)
    assert patch.size() == 356
    assert patch.countComponents() == 2
    counts = {}
    for (slot, _), (k, _) in ports.items():
        owner = patch.tetrahedron(k).component()
        counts.setdefault(owner.size(), []).append(slot[:3])
    assert sorted(counts[49]) == [(1, -1, "X"), (2, -1, "Y"), (2, 1, "X"), (2, 1, "Y")]
    assert sorted(counts[307]) == [(1, -1, "Y"), (1, 1, "Y")]
    assert sorted(b.eulerChar() for b in patch.boundaryComponents()) == [0, 2]
    return patch, ports


def check_boundary_partition(before, data, disk):
    from verify_interleaved_comparisons_with_boundary_collapses import restore_edges, current_cells
    from verify_comparison_drill_with_an_ordered_y_port import read_face

    patch, ports, local = cut_interfaces(before)
    assert patch.size() == 344 and patch.isConnected() and patch.isOrientable()
    assert patch.countBoundaryComponents() == 1 and patch.boundaryComponent(0).eulerChar() == 0
    assert patch.homology().rank() == 1 and patch.homology().countInvariantFactors() == 0
    rim = set()
    for saved in data["pb"]:
        i, = restore_edges(saved, current_cells(before))
        em = next(e for e in before.edge(i).embeddings() if e.simplex().index() in local)
        edge = local[em.simplex().index()].edge(em.face())
        assert edge.isBoundary()
        rim.add(edge.index())
    endpoints = [{patch.edge(e).vertex(j).index() for j in (0, 1)} for e in rim]
    assert len(endpoints) == 2 and len(endpoints[0]) == 2 and endpoints[0] == endpoints[1]
    contact_edges, contact_vertices = set(), set()
    for saved in disk:
        em = next(e for e in read_face(before, saved).embeddings() if e.simplex().index() in local)
        f = local[em.simplex().index()].triangle(em.face())
        contact_edges.update(f.edge(j).index() for j in range(3) if f.edge(j).isBoundary())
        contact_vertices.update(f.vertex(j).index() for j in range(3) if f.vertex(j).isBoundary())
    assert contact_edges == rim and contact_vertices == endpoints[0]

    around = defaultdict(set)
    faces = {f.index() for f in patch.triangles() if f.isBoundary()}
    for i in faces:
        for j in range(3):
            edge = patch.triangle(i).edge(j).index()
            if edge not in rim:
                around[edge].add(i)
    neighbours = defaultdict(set)
    for row in around.values():
        for i in row:
            neighbours[i].update(row)
    regions = []
    while faces:
        queue = [faces.pop()]
        region = set(queue)
        while queue:
            here = queue.pop()
            new = neighbours[here] & faces
            queue.extend(new)
            region.update(new)
            faces.difference_update(new)
        regions.append(region)
    regions.sort(key=len)
    assert [len(region) for region in regions] == [24, 50]
    for (key, facet), (index, change) in ports.items():
        face = patch.tetrahedron(index).triangle(change[facet]).index()
        side = 1 if key[0] == 1 and key[2] == "Y" else 0
        assert face in regions[side]


def face_table(order, patch, ports):
    source, keys = site_coordinates(order)
    by_key = {v: k for k, v in keys.items()}
    odds = [j for j in order if j % 2]
    replacements = {}
    result = {}
    for site in range(1, len(order), 2):
        def name(index):
            owner = patch.tetrahedron(index).component().size()
            return (owner, site if owner == 49 else odds.index(site), index)

        for cell in patch.tetrahedra():
            i = cell.index()
            for j in range(4):
                other = cell.adjacentTetrahedron(j)
                value = None if other is None else (name(other.index()), cell.adjacentGluing(j))
                result[name(i), j] = value
        for (key, facet), (i, perm) in ports.items():
            actual = (site + key[0] - 1, *key[1:])
            replacements[by_key[actual], facet] = (name(i), perm)
    for i, key in keys.items():
        if key[0] == "root":
            for j in range(4):
                replacements[i, j] = (key, R.Perm4())
                result[key, j] = None
    for (i, j), (name, change) in replacements.items():
        old = source.tetrahedron(i)
        peer = old.adjacentTetrahedron(j)
        if peer is None:
            continue
        other_name, translate = replacements[peer.index(), old.adjacentFacet(j)]
        assert result[name, change[j]] is None
        result[name, change[j]] = (other_name, translate * old.adjacentGluing(j) * change.inverse())
    return result


def verify(folded):
    patch, ports = extract(folded)
    even = (6, 2, 4)
    baseline = face_table((1, 3, 5) + even, patch, ports)
    for odd in permutations((1, 3, 5)):
        assert face_table(odd + even, patch, ports) == baseline
    print("The 49- and 307-tetrahedron components separate the odd Y ports. "
          "All six odd orders give the identical numbered face table.")


if __name__ == "__main__":
    from verify_local_y_finger_and_bigon import folded_fixture

    folded, _ = folded_fixture(before_fold=check_boundary_partition)
    verify(folded)
