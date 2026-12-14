"""Route the remaining free generators through true link edges and certify every attaching word."""

from argparse import ArgumentParser
from collections import deque
from random import Random

from verify_bulk_permutation_edge_registers import at, bulk, cells, read


def initial_rotations(permutation):
    """Read both counterclockwise rotations directly from Regina's oriented triangles."""
    tri = bulk(permutation)
    q, h, d = [at(tri, flag) for flag in ((0, 0), (0, 2), (0, 3))]
    initial_cell, = cells(tri, q, h, d, read(tri, permutation)).values()
    marks = {f: i for i, faces in initial_cell.items() for f in faces}
    vertex = tri.vertex(q)
    surface, inclusion = vertex.buildLink(), vertex.buildLinkInclusion()
    rows = []
    for material in (h, d):
        start = next((t.index(), c) for t in surface.triangles() for c in range(3)
                     if tri.tetrahedron(inclusion.tetImage(t.index()))
                     .vertex(inclusion.facePerm(t.index())[c]).index() == material)
        i, c = start
        row = []
        while True:
            t = surface.triangle(i)
            ahead, behind = (c+t.orientation()) % 3, (c-t.orientation()) % 3
            tet = tri.tetrahedron(inclusion.tetImage(i))
            face = tet.triangle(inclusion.facePerm(i)[behind]).index()
            if face in marks:
                row.append(face)
            i, c = t.adjacentTriangle(ahead).index(), t.adjacentGluing(ahead)[c]
            if (i, c) == start:
                break
        assert len(row) == 2 * len(permutation)
        rows.append(row)
    banks = {}
    for place, first in enumerate(rows[0]):
        second = rows[0][(place+1) % len(rows[0])]
        if marks[first] == marks[second]:
            banks[first], banks[second] = 2*marks[first], 2*marks[first]+1
    return [[banks[f] for f in row] for row in rows]


class Routing:
    def __init__(self, rows, keep_rims, keep_shortcuts=False):
        n, = {len(row) for row in rows}
        self.rotations = dict(enumerate(rows))
        self.ends = {e: (0, 1) for e in range(n)}
        self.material = {0: 0, 1: 1}
        self.reference = {0, 1}
        self.virgin = set(range(1, n//2))
        self.next_vertex, self.next_edge, self.next_material = 2, n, 2
        self.keep_shortcuts = keep_shortcuts
        self.keep_rims = keep_rims or keep_shortcuts
        self.check_packets()

    def check_packets(self):
        positions = {v: {e: i for i, e in enumerate(row)} for v, row in self.rotations.items()}
        for i in self.virgin:
            a, b = 2*i, 2*i+1
            assert self.ends[a] == self.ends[b]
            for v in self.ends[a]:
                row = self.rotations[v]
                assert row[(positions[v][a]+1) % len(row)] == b

    def vertex(self, material):
        v = self.next_vertex
        self.next_vertex += 1
        self.material[v] = material
        return v

    def edge(self, u, v):
        assert self.material[u] != self.material[v]
        e = self.next_edge
        self.next_edge += 1
        self.ends[e] = u, v
        self.reference.add(e)
        return e

    def path(self, start, goal):
        queue = deque([start])
        parents = {start: None}
        while goal not in parents:
            v = queue.popleft()
            for e in self.rotations[v]:
                if e not in self.reference:
                    continue
                a, b = self.ends[e]
                w = b if v == a else a
                if w not in parents:
                    parents[w] = v, e
                    queue.append(w)
        vertices, edges = [goal], []
        while vertices[-1] != start:
            v, e = parents[vertices[-1]]
            vertices.append(v)
            edges.append(e)
        return vertices[::-1], edges[::-1]

    def compress(self, letter, bank):
        assert letter in self.virgin
        selected, mate = 2*letter+bank, 2*letter+1-bank
        h, d = self.ends[selected]
        path, reference_edges = self.path(d, h)
        vertices, cycle = [h, *path[:-1]], [selected, *reference_edges]
        assert len(vertices) == len(set(vertices)) == len(cycle)
        assert self.ends[mate] == (h, d) and set(reference_edges) <= self.reference
        self.virgin.remove(letter)

        # The two directions lead to one common fresh material cone vertex.
        z = [self.vertex(self.next_material) for _ in range(2)]
        self.next_material += 1
        copies, sectors = [], []
        for i, old in enumerate(vertices):
            row = self.rotations.pop(old)
            cut = row.index(cycle[i])
            ordered = row[cut:] + row[:cut]
            stop = ordered.index(cycle[i-1])
            sectors.append([ordered[1:stop], ordered[stop+1:]])
            copies.append([self.vertex(self.material[old]) for _ in range(2)])

        # The two face-centre directions for a selected face also have the same
        # material endpoint. The conservative graph simply omits these directions.
        midpoints = []
        if self.keep_rims:
            for _ in cycle:
                midpoints.append([self.vertex(self.next_material) for _ in range(2)])
                self.next_material += 1
        shortcuts = []
        if self.keep_shortcuts:
            for i in range(len(vertices)):
                following = (i+1) % len(vertices)
                shortcuts.append([self.edge(copies[i][s], copies[following][s]) for s in range(2)])
        incident = {}
        for bank in range(2):
            spokes = []
            for i, old in enumerate(vertices):
                v = copies[i][bank]
                kept = sectors[i][bank]
                for e in kept:
                    a, b = self.ends[e]
                    self.ends[e] = (v if a == old else a, v if b == old else b)
                spoke = self.edge(v, z[bank])
                spokes.append(spoke)
                self.rotations[v] = [*kept, spoke]
                if self.keep_rims:
                    before = self.edge(midpoints[i-1][bank], v)
                    after = self.edge(v, midpoints[i][bank])
                    incident[i, bank, 'before'] = before
                    incident[i, bank, 'after'] = after
                    first, last = (after, before) if bank == 0 else (before, after)
                    if self.keep_shortcuts:
                        forward, backward = shortcuts[i][bank], shortcuts[i-1][bank]
                        f, b = (forward, backward) if bank == 0 else (backward, forward)
                        kept = [f, *kept, b]
                    self.rotations[v] = [first, *kept, last, spoke]
                    tip = self.edge(midpoints[i][bank], z[bank])
                    spokes.append(tip)
            self.rotations[z[bank]] = spokes[::-1] if bank == 0 else spokes
            if self.keep_rims:
                for i, pair in enumerate(midpoints):
                    back = incident[i, bank, 'after']
                    front = incident[(i+1) % len(vertices), bank, 'before']
                    rims = (front, back) if bank == 0 else (back, front)
                    self.rotations[pair[bank]] = [*rims, spokes[2*i+1]]

        for e in cycle:
            del self.ends[e]
            self.reference.discard(e)
        self.reference.add(mate)
        u, v = self.ends[mate]
        shore = {w: bank for pair in copies for bank, w in enumerate(pair)}
        assert shore[u] != shore[v]
        assert self.material[u] == 0 and self.material[v] == 1
        # Each of the two caps has a physical spoke to all old cycle directions.
        for bank in range(2):
            neighbours = {self.ends[e][0] for e in self.rotations[z[bank]]}
            assert all(pair[bank] in neighbours for pair in copies)
        return cycle


def run(permutation, seed, samples, keep_rims, keep_shortcuts=False):
    graph = Routing(initial_rotations(permutation), keep_rims, keep_shortcuts)
    rng = Random(seed)
    letters = list(range(1, len(permutation)))
    rng.shuffle(letters)
    certificate = []
    while letters:
        if samples == 1:
            chosen = letters.pop()
        else:
            options = rng.sample(letters, min(len(letters), samples))
            chosen = min(options, key=lambda i: len(graph.path(*graph.ends[2*i])[1]))
            letters.remove(chosen)
        bank = rng.randrange(2)
        cycle = graph.compress(chosen, bank)
        graph.check_packets()
        certificate.append((chosen, cycle))
    # Each listed relation e_chosen = e_0 deletes one unused theta-group
    # generator. Its other sides had previously certified reference classes.
    assert sorted(i for i, _ in certificate) == list(range(1, len(permutation)))
    return certificate


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--width', type=int, default=32)
    parser.add_argument('--seed', type=int, default=310113)
    parser.add_argument('--samples', type=int, default=1)
    parser.add_argument('--keep-rims', action='store_true')
    parser.add_argument('--keep-shortcuts', action='store_true',
                        help='also retain each pair of old one-edge diagonals on the two banks')
    parser.add_argument('--certificate', action='store_true')
    args = parser.parse_args()
    assert args.width >= 3 and args.samples >= 1
    permutation = list(range(args.width))
    Random(args.seed).shuffle(permutation)
    certificate = run(permutation, args.seed, args.samples, args.keep_rims, args.keep_shortcuts)
    lengths = [len(c) for _, c in certificate]
    print(f'{len(lengths)} distinct primitive relations, total true cycle length {sum(lengths)}, maximum {max(lengths)}')
    print(f'Certified sphere volume at most {8*args.width + 6*sum(lengths)} tetrahedra.')
    if args.certificate:
        print('Permutation:', permutation)
        for i, cycle in certificate:
            print(f'e_{i} = e_0 via {cycle}')
