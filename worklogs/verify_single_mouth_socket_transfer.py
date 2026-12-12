"""Excise a triangulated bus and its attached plugs, preserving every socket face."""

from collections import Counter, defaultdict
from itertools import combinations

from verify_independent_book_page_cuts import assemble_cells


def annulus(outer, inner):
    faces = []
    for i in range(3):
        j = (i + 1) % 3
        faces.extend(((outer[i], outer[j], inner[j]), (outer[i], inner[j], inner[i])))
    return faces


def surface(slots):
    next_vertex = iter(range(2 + slots + 3, 10000))

    def triangle():
        return tuple(next(next_vertex) for _ in range(3))

    ring = list(range(2, 2 + slots + 3))
    faces, patches, mouth = [], [], None
    for i, v in enumerate(ring):
        w = ring[(i + 1) % len(ring)]
        outer = (0, v, w)
        faces.append((1, v, w))
        if i == slots:
            mouth = triangle()
            faces.extend((*annulus(outer, mouth), mouth))
        elif i < slots:
            top, foot = triangle(), triangle()
            centre = next(next_vertex)
            little, protected = [], []
            for j, x in enumerate(foot):
                subsite = triangle()
                protected.append(subsite)
                little.extend(annulus((centre, x, foot[(j + 1) % 3]), subsite))
                little.append(subsite)
            whole = annulus(top, foot) + little
            faces.extend(annulus(outer, top) + whole)
            patches.append((whole, little, *protected))
        else:
            faces.append(outer)
    return faces, patches, mouth


def prisms(faces, low, high):
    cells = []
    for face in faces:
        a, b, c = sorted(face)
        for tet in ((low(a), high(a), high(b), high(c)),
                    (low(a), low(b), high(b), high(c)),
                    (low(a), low(b), low(c), high(c))):
            if len(set(tet)) == 4:
                cells.append(tet)
    return cells


def boundary_of(cells):
    degree = Counter(frozenset(face) for tet in cells for face in combinations(tet, 3))
    assert set(degree.values()) <= {1, 2}
    return {face for face, count in degree.items() if count == 1}


def check_disk(faces):
    vertices = set().union(*faces)
    links = defaultdict(list)
    counts = Counter()
    for face in faces:
        for x in face:
            edge = frozenset(face - {x})
            counts[edge] += 1
            links[x].append(edge)
    assert set(counts.values()) == {1, 2}
    assert len(vertices) - len(counts) + len(faces) == 1
    for edges in links.values():
        seen = set(edges[0])
        while True:
            larger = seen.union(*(e for e in edges if seen & e))
            if seen == larger:
                break
            seen = larger
        assert seen == set().union(*edges)
        deg = Counter(x for e in edges for x in e)
        assert set(deg.values()) <= {1, 2} and list(deg.values()).count(1) in (0, 2)
    return len(faces)


def run(slots):
    faces, patches, mouth = surface(slots)
    pins = set(mouth).union(*(c for _, _, c, _, _ in patches))

    def old(x):
        return 0, x

    def outer(x):
        return (0 if x in pins else 1), x

    def middle(x):
        return 2, x

    def top(x):
        return 3, x

    bus = [(("cone",), *map(old, f)) for f in faces]
    outside = prisms(faces, old, outer)
    original, _, old_boundary = assemble_cells(bus + outside)
    assert original.isBall()
    bus_skin = boundary_of(bus)
    footprint = {frozenset(map(old, mouth))}
    footprint.update(frozenset(map(old, c)) for _, _, c, _, _ in patches)
    assert old_boundary & bus_skin == footprint

    sleeves, plugs = [], []
    frontier = bus_skin - footprint
    sockets = set()
    for whole, foot, c, left, right in patches:
        sleeves.extend(prisms(whole, outer, middle))
        sleeves.extend(prisms(whole, middle, top))
        plug = prisms(foot, outer, middle)
        plugs.extend(plug)
        frontier |= boundary_of(plug) - {frozenset(map(old, c))}
        sockets.update((frozenset(map(outer, left)), frozenset(map(outer, right))))

    enlarged, _, covered_boundary = assemble_cells(bus + outside + sleeves)
    assert enlarged.isBall() and not sockets & covered_boundary
    removable = boundary_of(bus + plugs)
    assert removable & covered_boundary == {frozenset(map(old, mouth))}
    assert frontier == removable - covered_boundary
    plug_tets = {frozenset(tet) for tet in plugs}
    remaining = outside + [tet for tet in sleeves if frozenset(tet) not in plug_tets]
    new_ball, wits, new_boundary = assemble_cells(remaining)
    assert new_ball.isBall() and frontier <= new_boundary and sockets <= frontier
    assert len({new_ball.tetrahedron(t).vertex(i).index() for t, i in wits.values()}) == len(wits)
    return len(sockets), check_disk(frontier), new_ball.size()


if __name__ == "__main__":
    for count in (1, 3, 7):
        sockets, faces, tets = run(count)
        print(f"{count} plugs, {sockets} unchanged socket triangles "
              f"on a {faces}-triangle frontier disk in a {tets}-tetrahedron ball")
