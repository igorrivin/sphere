"""Two actual spherical cuts, freely rotatable after each other's surgeries."""

from collections import defaultdict, deque
from itertools import pairwise

from regina import engine as R


def ordered_edge(a, b):
    return frozenset((a, b))


def simplex_key(vertices):
    return frozenset(vertices)


def rotate(point, shift, n):
    x, y = point
    return (x, y) if abs(y) == 4 else ((x + 4 * shift) % (4 * n), y)


def rim(site):
    x = 4 * site
    return (
        (x + 3, 0),
        (x + 3, 1),
        (x + 2, 1),
        (x + 1, 1),
        (x + 1, 0),
        (x + 1, -1),
        (x + 2, -1),
        (x + 3, -1),
    )


def page(n):
    faces = []
    for x in range(4 * n):
        yx = (x + 1) % (4 * n)
        for y in range(-3, 3):
            if x % 4 in (1, 2) and y in (-1, 0):
                continue
            a, b, c, d = (x, y), (yx, y), (x, y + 1), (yx, y + 1)
            faces.extend(((a, b, d), (a, d, c)))
        for side in (-1, 1):
            faces.append(((0, 4 * side), (x, 3 * side), (yx, 3 * side)))
    return faces


def swap(i):
    return 1 - i if i in (0, 1) else i


def offset(i):
    return 4 if i in (0, 1) else 0


def seam(site, upper):
    return swap(site) if upper else site


def paths(n, upper):
    result = [[(4 * i + 3, 0), (4 * i + 4, 0), (4 * i + 5, 0)] for i in range(n - 1)]
    if upper:
        result[0].reverse()
        result[1] = [
            (1, 0),
            (0, 0),
            (0, 1),
            *((x, 2) for x in range(9)),
            (8, 1),
            (8, 0),
            (9, 0),
        ]
    return result


class Cones:
    def __init__(self):
        self.tri = R.Triangulation3()

    def cone(self, faces):
        radial = defaultdict(list)
        base = {}
        for name, local, field in faces:
            t = self.tri.newTetrahedron()
            base[name] = (t, tuple(field))
            for j in range(3):
                edge = frozenset(local[:j] + local[j + 1 :])
                radial[edge].append((t, j + 1, (None, *local)))
        for pair in radial.values():
            assert len(pair) == 2
            (a, i, u), (b, j, v) = pair
            p = [j if k == i else v.index(x) for k, x in enumerate(u)]
            a.join(i, b, R.Perm4(*p))
        return base

    @staticmethod
    def join(first, second, translate=lambda x: x):
        a, u = first
        b, v = second
        a.join(0, b, R.Perm4(0, *(1 + v.index(translate(x)) for x in u)))


def outside(mesh, n, panel):
    unified = [{}, {}]
    for side in (0, 1):
        for i in range(n):
            for k in range(8):
                j = seam(i, side)
                raw = rim(j)[(k + side * offset(i)) % 8]
                unified[side][raw] = ("rim", i, k)

    def key(side, p):
        return unified[side].get(p, (side, *p))

    paths_by_side = [paths(n, side) for side in (0, 1)]
    curves = {}
    for j in range(n - 1):
        for side in (0, 1):
            path = [key(side, p) for p in paths_by_side[side][j]]
            for a, b in pairwise(path):
                assert ordered_edge(a, b) not in curves
                curves[ordered_edge(a, b)] = j
    faces = [
        (side, f, tuple(key(side, x) for x in f)) for side in (0, 1) for f in panel
    ]
    across = defaultdict(list)
    for j, (_, _, f) in enumerate(faces):
        for k in range(3):
            across[ordered_edge(f[k], f[k - 1])].append(j)
    assert all(len(pair) == 2 for pair in across.values())
    assert set(curves) <= across.keys()
    parent = {}

    def find(x):
        while x in parent:
            x = parent[x]
        return x

    for e, (a, b) in across.items():
        if e not in curves:
            for x in e:
                i, j = find((a, x)), find((b, x))
                if i != j:
                    parent[i] = j
    cut_faces = []
    boundary = defaultdict(list)
    for i, (side, raw, f) in enumerate(faces):
        copies = tuple(find((i, x)) for x in f)
        cut_faces.append(((side, simplex_key(raw)), copies, raw))
        for k in range(3):
            e = ordered_edge(f[k], f[k - 1])
            if e in curves:
                boundary[curves[e]].append((copies[k], copies[k - 1], e))
    close = defaultdict(list)
    for j, segments in boundary.items():
        by_vertex = defaultdict(list)
        for u, v, e in segments:
            by_vertex[u].append((v, e))
            by_vertex[v].append((u, e))
        assert all(len(row) == 2 for row in by_vertex.values())
        unused = set(by_vertex)
        banks = 0
        while unused:
            start = next(iter(unused))
            v, prev = start, None
            while v in unused:
                unused.remove(v)
                u, e = next((u, e) for u, e in by_vertex[v] if u != prev)
                tag = ("close", j, banks, e)
                cap = ("cut-cap", j, banks)
                cut_faces.append((tag, (cap, v, u), ("cap", v[1], u[1])))
                close[j, e].append(tag)
                prev, v = v, u
            assert v == start
            banks += 1
        assert banks == 2
    assert len(boundary) == n - 1
    verts = {v for _, f, _ in cut_faces for v in f}
    assert 2 * len(verts) - len(cut_faces) == 4
    ports = mesh.cone(cut_faces)
    for pair in close.values():
        assert len(pair) == 2
        mesh.join(*(ports[x] for x in pair))
    return ports


def main_ball(mesh, n, panel):
    faces = [(("main", simplex_key(f)), f, f) for f in panel]
    for i in range(n):
        r = rim(i)
        for k in range(8):
            f = (("disk", i), r[k], r[(k + 1) % 8])
            faces.append((("cap", i, k), f, ("cap", k, (k + 1) % 8)))
    return mesh.cone(faces)


def lens(mesh):
    faces = []
    for side in (0, 1):
        for k in range(8):
            f = (("pole", side), k, (k + 1) % 8)
            faces.append(((side, k), f, ("cap", k, (k + 1) % 8)))
    return mesh.cone(faces)


def advance(n, state, side, move):
    a, b, payload, phase = state
    output = [None] * n
    phases = [None] * n
    for i in range(n):
        j = swap((swap(i) + move) % n) if side else (i + move) % n
        output[j] = payload[i]
        phases[j] = (phase[i] + side * (offset(j) - offset(i))) % 8
    return (
        (a - (1 - side) * move) % n,
        (b - side * move) % n,
        tuple(output),
        tuple(phases),
    )


def timeslope(q):
    return lambda x: x if x == "cap" else (x + q) % 8


def build(n, state):
    a, b, payload, phase = state
    mesh = Cones()
    panel = page(n)
    outside_ports = outside(mesh, n, panel)
    balls = [main_ball(mesh, n, panel) for _ in range(2)]
    lenses = [lens(mesh) for _ in range(n)]
    for side, shift in enumerate((a, b)):
        for f in panel:
            u = outside_ports[side, simplex_key(f)]
            v = balls[side]["main", simplex_key(rotate(p, shift, n) for p in f)]
            mesh.join(u, v, lambda p, angle=shift: rotate(p, angle, n))
        for i in range(n):
            src = lenses[payload[i]]
            target = (seam(i, side) + shift) % n
            q = (side * offset(i) - phase[i]) % 8
            for k in range(8):
                u = src[side, k]
                v = balls[side]["cap", target, (k + q) % 8]
                mesh.join(u, v, timeslope(q))
    tri = mesh.tri
    assert tri.isClosed() and tri.isOrientable() and tri.isValid()
    cut_addresses = []
    for side in range(2):
        seeds = [outside_ports[side, simplex_key(f)][0] for f in panel]
        seeds.extend(lenses[i][1 - side, k][0] for i in range(n) for k in range(8))
        cut = [tet.triangle(0) for tet in seeds]
        addresses = {(tet.index(), 0) for tet in seeds}
        addresses.update((tet.adjacentTetrahedron(0).index(), 0) for tet in seeds)
        cut_addresses.append(addresses)
        edges = defaultdict(list)
        links = defaultdict(lambda: defaultdict(set))
        for face in cut:
            ident = face.index()
            for k in range(3):
                eg = [face.edge((k + d) % 3).index() for d in (1, 2)]
                neighbours = links[face.vertex(k).index()]
                neighbours[eg[0]].add(eg[1])
                neighbours[eg[1]].add(eg[0])
                edges[face.edge(k).index()].append(ident)
        adj = defaultdict(set)
        for pair in edges.values():
            assert len(pair) == 2
            u, v = pair
            adj[u].add(v)
            adj[v].add(u)
        assert connected(adj)
        for link in links.values():
            assert all(len(row) == 2 for row in link.values()) and connected(link)
        assert len(links) - len(edges) + len(cut) == 2
    assert cut_addresses[0].isdisjoint(cut_addresses[1])
    gluings = {
        (t.index(), f): (t.adjacentTetrahedron(f).index(), t.adjacentGluing(f).str())
        for t in tri.tetrahedra()
        for f in range(4)
    }
    return tri, cut_addresses, gluings


def connected(adj):
    seen = set()
    todo = [next(iter(adj))]
    while todo:
        v = todo.pop()
        if v not in seen:
            seen.add(v)
            todo.extend(adj[v] - seen)
    return len(seen) == len(adj)


def check_permutations(n):
    start = (0, 0, tuple(range(n)))
    seen = {start}
    todo = deque([start])
    while todo:
        a, b, p = todo.popleft()
        for side in (0, 1):
            aa, bb, pp, _ = advance(n, (a, b, p, (0,) * n), side, 1)
            new = aa, bb, pp
            if new not in seen:
                seen.add(new)
                todo.append(new)
    from math import factorial

    assert sum(a == b == 0 for a, b, _ in seen) == factorial(n) // 2
    return len(seen)


def check():
    for n in (5, 6):
        print(f"{n} sites: {check_permutations(n)} gauge/occupancy states")
    n = 5
    state = (0, 0, tuple(range(n)), (0,) * n)
    old = None
    for move in [None, (0, 1), (1, 1), (0, -1), (1, -1)]:
        if move:
            state = advance(n, state, *move)
        native, cuts, table = build(n, state)
        if old is not None:
            changed = {k for k in table if table[k] != old[k]}
            assert changed and changed <= cuts[move[0]]
        old = table
        size = native.size()
        native.simplify()
        assert native.isSphere()
        print(f"{size} tetrahedra: gauge {state[:2]}, payloads {state[2]}, sphere")
    assert state[:2] == (0, 0) and state[2] != tuple(range(n))


if __name__ == "__main__":
    check()
