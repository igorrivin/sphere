"""Cut the six station ports, then test literal face-table invariance under odd permutations."""
from collections import Counter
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


def extract(folded):
    """Use the four-site fixture immediately after its first local pole fold."""
    source, keys = site_coordinates(FIXTURE_ORDER)
    outside = {i for i, key in keys.items() if key[0] not in (1, 2)}
    kept = [cell for cell in folded.tetrahedra() if not cell.description().isdigit()
            or int(cell.description()) not in outside]
    patch = R.Triangulation3()
    local = {cell.index(): patch.newTetrahedron() for cell in kept}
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
    assert len(ports) == 6 and patch.size() == 356 and patch.isValid()
    assert patch.countComponents() == 2
    counts = {}
    for (slot, _), (k, _) in ports.items():
        owner = patch.tetrahedron(k).component()
        counts.setdefault(owner.size(), []).append(slot[:3])
    assert sorted(counts[49]) == [(1, -1, "X"), (2, -1, "Y"), (2, 1, "X"), (2, 1, "Y")]
    assert sorted(counts[307]) == [(1, -1, "Y"), (1, 1, "Y")]
    assert sorted(b.eulerChar() for b in patch.boundaryComponents()) == [0, 2]
    return patch, ports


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

    folded, _ = folded_fixture()
    verify(folded)
