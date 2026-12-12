"""Check the sparse alignments and cut/cap actual sphere interfaces using Regina."""

from collections import defaultdict
from itertools import combinations, permutations, product
from random import Random

try:
    from regina import Perm4, Triangulation3
except ImportError:
    from regina.engine import Perm4, Triangulation3


def local_groups(values):
    groups = defaultdict(list)
    for t, value in enumerate(values):
        groups[value].append(t)
    return tuple(sorted(tuple(times) for times in groups.values()))


def check_headers():
    total = 0
    for g, offsets, r in [(3, (0, 1), 3), (4, (0, 2), 2), (4, (0, 1, 3), 3)]:
        allowed = [p for p in permutations(range(g))
                   if all((x - a) % g in offsets for a, x in enumerate(p))]
        records = set()
        for data in product(allowed, repeat=r):
            columns = []
            for a in range(g):
                sequence = [(a + h) % g for h in offsets] + [row[a] for row in data]
                groups = local_groups(sequence)
                decoded = {}
                for group in groups:
                    header, = [t for t in group if t < len(offsets)]
                    for t in group:
                        if t >= len(offsets):
                            decoded[t - len(offsets)] = (a + offsets[header]) % g
                assert [decoded[t] for t in range(r)] == [row[a] for row in data]
                columns.append(groups)
            records.add(tuple(columns))
            total += 1
        assert len(records) == len(allowed) ** r
    return total


def acyclic(allowed, unpinned):
    remaining = set(unpinned)
    while remaining:
        leaf = next((i for i in remaining if not any(i != j and (i, j) in allowed
                                                     for j in remaining)), None)
        if leaf is None:
            return False
        remaining.remove(leaf)
    return True


def check_forcing():
    rng = Random(251212)
    cases = 0
    for g in range(2, 6):
        pairs = [(a, b) for a in range(g) for b in range(g) if a != b]
        for _ in range(80):
            allowed = {(i, i) for i in range(g)} | {edge for edge in pairs if rng.randrange(2)}
            completions = [p for p in permutations(range(g))
                           if all((i, j) in allowed for i, j in enumerate(p))]
            for mask in range(1 << g):
                free = [i for i in range(g) if mask & (1 << i)]
                count = sum(all(p[i] == i for i in range(g) if i not in free)
                            for p in completions)
                assert (count == 1) == acyclic(allowed, free)
                cases += 1
    return cases


AXES = tuple(permutations(range(3)))


def stair_tets(corner):
    for order in AXES:
        cur = list(corner)
        vertices = [tuple(cur)]
        for a in order:
            cur[a] += 1
            vertices.append(tuple(cur))
        yield tuple(vertices)


class CubicalChambers:
    """Each missing interior unit cube has the same twelve-triangle sphere."""

    def __init__(self):
        self.tri = Triangulation3()
        self.book = {}

    def add_tet(self, vertices, exposed):
        tet = self.tri.newTetrahedron()
        for i in range(4):
            key = frozenset(vertices[:i] + vertices[i + 1:])
            other = exposed.pop(key, None)
            if other is None:
                exposed[key] = (tet, i, vertices)
            else:
                self.pair((tet, i, vertices), other, lambda v: v)

    @staticmethod
    def pair(left, right, mapping):
        a, i, va = left
        b, j, vb = right
        image = [j if k == i else vb.index(mapping(v)) for k, v in enumerate(va)]
        a.join(i, b, Perm4(*image))

    def chamber(self, name, sockets):
        xs = [1 + 2 * k for k in range(len(sockets))]
        holes = {(x, 1, 1) for x in xs}
        width = max(xs, default=1) + 2
        faces = {}
        for cell in product(range(width), range(3), range(3)):
            if cell not in holes:
                for tet in stair_tets(cell):
                    self.add_tet(tet, faces)
        socket_faces = {}
        for x, s in zip(xs, sockets):
            local = {}
            for tet in stair_tets((x, 1, 1)):
                for face in combinations(tet, 3):
                    key = frozenset(face)
                    if key in faces:
                        labels = frozenset((a-x, b-1, c-1) for a, b, c in face)
                        local[labels] = faces.pop(key)
            assert len(local) == 12
            socket_faces[s] = ((x, 1, 1), local)
        outer = list(faces)
        for face in outer:
            self.add_tet(tuple(sorted(face)) + ((-1, -1, -1),), faces)
        assert not faces
        for s, value in socket_faces.items():
            self.book[name, s] = value

    def glue(self, left, right):
        (la, fa), (lb, fb) = self.book[left], self.book[right]
        for face, occurrence in fa.items():
            opposite = frozenset(tuple(1 - v for v in vertex) for vertex in face)
            def turn(vertex):
                return tuple(lb[k] + 1 - (vertex[k] - la[k]) for k in range(3))
            self.pair(occurrence, fb[opposite], turn)

    def cut_and_cap(self, left, right):
        _, first = self.book[left]
        for tet, side, _ in first.values():
            tet.unjoin(side)
        for end in [left, right]:
            _, boundary = self.book[end]
            faces = {frozenset(verts[:side] + verts[side+1:]): (tet, side, verts)
                     for tet, side, verts in boundary.values()}
            for key in tuple(faces):
                self.add_tet(tuple(sorted(key)) + ((-2, -2, -2),), faces)
            assert not faces


def check_surgery(blocks):
    # Each nested list is the chain of pieces retained from one old block.
    site_count = sum(sum(parts) for parts in blocks)
    carrier = CubicalChambers()
    carrier.chamber("centre", list(range(site_count)))
    rim = 0
    cuts = []
    for b, parts in enumerate(blocks):
        for j, size in enumerate(parts):
            sockets = list(range(size))
            if j:
                sockets.append("in")
            if j + 1 < len(parts):
                sockets.append("out")
            carrier.chamber((b, j), sockets)
            for local in range(size):
                carrier.glue(("centre", rim), ((b, j), local))
                rim += 1
            if j:
                link = (((b, j-1), "out"), ((b, j), "in"))
                carrier.glue(*link)
                cuts.append(link)
    assert rim == site_count
    genus = site_count - len(blocks)
    volume = carrier.tri.size()
    for i in range(len(cuts) + 1):
        tri = carrier.tri
        assert tri.isValid() and tri.isClosed() and tri.isConnected() and tri.isOrientable()
        reduced = Triangulation3(tri)
        reduced.simplify()
        hom = reduced.homology()
        assert hom.rank() == genus - i and hom.countInvariantFactors() == 0
        if i < len(cuts):
            carrier.cut_and_cap(*cuts[i])
    return volume, carrier.tri.size()


if __name__ == "__main__":
    counts = check_headers(), check_forcing()
    samples = [check_surgery(x) for x in [[[1, 2], [1, 1]], [[2, 1, 1], [2]], [[1, 1, 1]]]]
    print(f"{counts[0]} complete cyclic-header readings, {counts[1]} forcing-set checks; "
          f"native cut/cap volumes {samples}")
