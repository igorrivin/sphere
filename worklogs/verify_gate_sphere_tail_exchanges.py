"""Check tail exchanges by cutting and regluing the actual eight-triangle sphere."""
from collections import defaultdict
from itertools import permutations

from verify_loop_rail_and_fusion_filler import intrinsic_disk
from verify_simultaneous_wing_restoration import R, require, sphere_books


def face_at(tri, side):
    cell, opposite = side
    return tri.tetrahedron(cell).triangle(opposite)


def opposite_side(tri, side):
    cell, face = side
    tet = tri.tetrahedron(cell)
    return tet.adjacentTetrahedron(face).index(), tet.adjacentGluing(face)[face]


def components(tri, cut):
    colours = {}
    for initial in tri.tetrahedra():
        root = initial.index()
        if root in colours:
            continue
        pending = [initial]
        colours[root] = root
        while pending:
            tet = pending.pop()
            for f in range(4):
                other = tet.adjacentTetrahedron(f)
                if tet.triangle(f).index() not in cut and other.index() not in colours:
                    colours[other.index()] = root
                    pending.append(other)
    return colours


class GateSphere:
    def __init__(self, n, m):
        self.tri, table, (o, x, _, z), stations = sphere_books(n, m)
        panels = [s[0] for row in stations for s in row]
        rails = {self.tri.tetrahedron(row[0][1]).edge(*row[0][3][:2]).index()
                 for row in stations}
        caps = [self.tri.tetrahedron(t).triangle(f).index()
                for t, f, corners in table.lookup((o, x, z))
                if self.tri.tetrahedron(t).edge(corners[o], corners[x]).index() in rails]
        require(len(set(caps)) == 2, 'Expected two reserve faces on the long rails')
        self.brick = components(self.tri, set(caps).union(*panels))
        endpoints = {self.brick[e.simplex().index()] for e in self.tri.triangle(caps[0]).embeddings()}
        self.left, self.right = sorted(endpoints)
        self.ports = defaultdict(list)
        self.at = {}
        for panel in panels:
            halves = defaultdict(list)
            for f in panel:
                for e in self.tri.triangle(f).embeddings():
                    i = e.simplex().index()
                    halves[self.brick[i]].append((i, e.face()))
            require(len(halves) == 2, 'An intact panel must have two distinct neighbours')
            for chamber, port in halves.items():
                require(len(port) == 3, 'A chamber must retain the three faces of its port')
                self.ports[chamber].append(port)
                for side in port:
                    self.at[side] = port
        require(all(len(ports) == 2 for ports in self.ports.values()), 'Expected two ports per chamber')
        self.cap = []
        for f in caps:
            e, = [e for e in self.tri.triangle(f).embeddings() if self.brick[e.simplex().index()] == self.left]
            self.cap.append((e.simplex().index(), e.face()))

    def paths(self):
        paths = []
        for start in self.ports[self.left]:
            chambers, gaps = [], [start]
            exit_port = start
            while True:
                opposite = opposite_side(self.tri, exit_port[0])
                other = self.brick[opposite[0]]
                entry = self.at[opposite]
                require({opposite_side(self.tri, s) for s in exit_port} == set(entry),
                        'A full panel must still be paired to a full panel')
                if other == self.right:
                    break
                require(other != self.left and other not in chambers, 'Expected a path between the two ends')
                chambers.append(other)
                exit_port, = [port for port in self.ports[other] if port != entry]
                gaps.append(exit_port)
            paths.append((chambers, gaps))
        require(len(set(paths[0][0] + paths[1][0])) == len(self.ports) - 2, 'Both paths must cover all chambers')
        return paths

    def exchange(self, cut_a, cut_b):
        tri = self.tri
        (a, gaps_a), (b, gaps_b) = self.paths()
        first, second = gaps_a[cut_a], gaps_b[cut_b]
        port_faces = [[face_at(tri, s) for s in port] for port in (first, second)]
        def gate(faces):
            corner_sets = [{t.vertex(k).index() for k in range(3)} for t in faces]
            private, = set.intersection(*corner_sets)
            rim = next(faces[0].edge(k).index() for k in range(3) if faces[0].vertex(k).index() == private)
            return private, rim

        (u, f), (v, g) = [gate(faces) for faces in port_faces]
        dome = [t.index() for row in port_faces for t in row]
        cap = [face_at(tri, s).index() for s in self.cap]
        intrinsic_disk(tri, dome, [f, g])
        intrinsic_disk(tri, cap, [f, g])
        cut_faces = dome + cap
        require(len(set(cut_faces)) == 8, 'Gate sphere needs eight different faces')
        shores = components(tri, set(cut_faces))
        require(len(set(shores.values())) == 2, 'The gate sphere must separate')
        shore = shores[self.cap[0][0]]
        ports = first + second + self.cap
        require(all(shores[i] == shore for i, _ in ports), 'Both prefixes must meet the cap shore')

        moving = [opposite_side(tri, s) for s in ports]
        def chart(site):
            i, h = site
            tet = tri.tetrahedron(i)
            return {tet.vertex(k).index(): k for k in range(4) if k != h}
        fixed_charts = [chart(s) for s in ports]
        moving_charts = [chart(s) for s in moving]
        exchange = {u: v, v: u}
        for cell, side in ports:
            tri.tetrahedron(cell).unjoin(side)
        for t, p in enumerate((3, 4, 5, 0, 1, 2, 7, 6)):
            i, h = ports[t]
            j, k = moving[p]
            perm = {a: moving_charts[p][exchange.get(z, z)] for z, a in fixed_charts[t].items()}
            perm[h] = k
            tri.tetrahedron(i).join(h, tri.tetrahedron(j), R.Perm4(*(perm[q] for q in range(4))))
        require(tri.isClosed() and tri.isOrientable() and tri.isValid() and tri.isConnected(), 'Bad regluing')
        new_paths = [row for row, _ in self.paths()]
        require(new_paths == [a[:cut_a] + b[cut_b:], b[:cut_b] + a[cut_a:]], 'Wrong recombination of chambers')

    def adjacent_swap(self, i):
        # Use the beginning of the second path as a temporary cut.
        self.exchange(i + 1, 0)
        self.exchange(i, 1)
        self.exchange(i, 0)
        self.exchange(i + 2, 0)


def verify():
    host = GateSphere(5, 2)
    (initial, _), (spare, _) = host.paths()
    require(len(initial) == 4 and len(spare) == 1, 'Fixture paths have unexpected lengths')
    size = host.tri.size()
    for order in permutations(initial):
        for i, desired in enumerate(order):
            active = host.paths()[0][0]
            for j in range(active.index(desired), i, -1):
                host.adjacent_swap(j - 1)
        require([p for p, _ in host.paths()] == [list(order), spare], 'Wrong terminal order')
        require(host.tri.size() == size, 'Exchanges must preserve the tetrahedron count')
    sample = R.Triangulation3(host.tri)
    sample.simplify()
    require(sample.isSphere(), 'Final sphere recognition')
    print(f'All 24 orders of four registered chambers reached on one {size}-tetrahedron sphere stock.')


if __name__ == '__main__':
    verify()
