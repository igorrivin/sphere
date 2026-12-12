"""Check the original carrier and both copies of a split station after two shellings."""

from collections import defaultdict, deque
from itertools import combinations, pairwise

from regina import engine as R

from verify_independent_book_page_cuts import assemble_cells
from verify_local_meridian_fan_edits import join


class NamedBall:
    def __init__(self, cells):
        self.tri, _, _ = assemble_cells(cells)
        self.cells = list(cells)

    def facets(self, boundary_only=False):
        for index, cell in enumerate(self.cells):
            tetrahedron = self.tri.tetrahedron(index)
            for opposite in range(4):
                if boundary_only and tetrahedron.adjacentTetrahedron(opposite) is not None:
                    continue
                names = frozenset(cell[:opposite] + cell[opposite + 1:])
                yield index, opposite, names

    def layer(self, cell, gluing_faces):
        old_boundary = list(self.facets(boundary_only=True))
        new = self.tri.newTetrahedron()
        self.cells.append(cell)
        for face in gluing_faces:
            key = frozenset(face)
            (old_index, old_side), = [(i, j) for i, j, names in old_boundary if names == key]
            new_side = next(j for j, name in enumerate(cell) if name not in key)
            join((self.tri.tetrahedron(old_index), self.cells[old_index], old_side),
                 (new, cell, new_side))
        return new.index()

    def cap_boundary_star(self, vertex, apex):
        sides = [(i, j) for i, j, names in self.facets(boundary_only=True) if vertex in names]
        cap_cells = []
        for index, opposite in sides:
            base = self.cells[index][:opposite] + self.cells[index][opposite + 1:]
            cap_cells.append(self.layer((apex, *base), [base]))
        for i, j in combinations(cap_cells, 2):
            left, right = self.cells[i], self.cells[j]
            shared = set(left).intersection(right)
            if len(shared) == 3:
                ls = next(k for k, name in enumerate(left) if name not in shared)
                rs = next(k for k, name in enumerate(right) if name not in shared)
                join((self.tri.tetrahedron(i), left, ls), (self.tri.tetrahedron(j), right, rs))
        return len(sides)

    def edge_ids(self, first, second):
        return {self.tri.tetrahedron(i).edge(cell.index(first), cell.index(second)).index()
                for i, cell in enumerate(self.cells) if first in cell and second in cell}

    def corners(self, node=None):
        for index, cell in enumerate(self.cells):
            tet = self.tri.tetrahedron(index)
            for corner, name in enumerate(cell):
                if node is None or name == node:
                    yield name, tet.vertex(corner).index()

    def face_corners(self, index, opposite):
        tet = self.tri.tetrahedron(index)
        return {name: tet.vertex(j).index() for j, name in enumerate(self.cells[index])
                if j != opposite}

    def remove(self, indices):
        for i in sorted(indices, reverse=True):
            self.tri.removeTetrahedron(self.tri.tetrahedron(i))
            self.cells.pop(i)


def actual_y_neighbour(ball, other):
    return {ball.tri.tetrahedron(i).vertex(cell.index('y')).index()
            for i, cell in enumerate(ball.cells) if 'y' in cell and other in cell}


def link_distance(ball, root, start, goal, avoid):
    graph = defaultdict(set)
    for i, cell in enumerate(ball.cells):
        if root not in cell:
            continue
        corner = cell.index(root)
        tet = ball.tri.tetrahedron(i)
        directions = [(tet.edge(corner, j).index(), tet.vertex(j).index())
                      for j, name in enumerate(cell) if name != root and name not in avoid]
        for left, right in combinations(directions, 2):
            graph[left].add(right)
            graph[right].add(left)
    starts = [d for d in graph if d[1] == start]
    queue = deque((d, 0) for d in starts)
    visited = set(starts)
    while queue:
        direction, distance = queue.popleft()
        if direction[1] == goal:
            return distance
        for neighbour in graph[direction] - visited:
            visited.add(neighbour)
            queue.append((neighbour, distance + 1))
    raise AssertionError('lost link route')


def cut_two_donors(ball, length):
    backing = [frozenset(s) for s in ('RVD', 'RDA', 'UAt', 'Uty', 'UVy',
                                      'cAt', 'cty', 'cyV', 'cVR', 'cRA')]
    active = [frozenset(s) for s in ('UVz', 'Uzy', 'AUy')]
    boundary = {key: (i, j) for i, j, key in ball.facets(boundary_only=True)}
    merged = R.Triangulation3(ball.tri)
    offset = merged.size()
    merged.insertTriangulation(ball.tri)
    for key in backing + active:
        i, j = boundary[key]
        names = ball.cells[i]
        join((merged.tetrahedron(i), names, j),
             (merged.tetrahedron(i + offset), names, j))
    assert merged.isValid() and merged.isBall()
    all_faces = list(ball.facets())
    copies = defaultdict(set)
    for begin in (0, offset):
        for x in range(length):
            cuts = [boundary[key] for key in backing]
            for a, b in [('A', 'U'), ('U', 'V')]:
                i, j = next((i, j) for i, j, key in all_faces if key == {a, b, x})
                cuts.append((i + begin, j))
                names = ball.cells[i]
                e = merged.tetrahedron(i + begin).edge(names.index(a), names.index(b))
                copies[(a, b)].add(e.index())
            divided = R.Triangulation3(merged)
            for i, j in cuts:
                tet = divided.tetrahedron(i)
                assert tet.adjacentTetrahedron(j) is not None
                tet.unjoin(j)
            parts = divided.triangulateComponents()
            assert divided.isValid() and len(parts) == 2 and all(piece.isBall() for piece in parts)
    assert all(len(indices) == 1 for indices in copies.values())
    return 2 * length


def check_reflected_gluing(ball, length):
    # The symbols in each face role refer to true vertices at the end hexagon.
    roles = {frozenset(raw): actual for raw, actual in
             [('UVz', 'UVz'), ('Uzy', 'UzL'), ('AUy', 'AUL'),
              ('UAt', 'UAt'), ('Uty', 'UtQ'), ('UVy', 'UVQ')]}
    swap = {'A': 'A', 'U': 'U', 'V': 'V', 'z': 'Q', 'Q': 'z', 'L': 't', 't': 'L'}
    sides = {}
    for i, j, raw in ball.facets(boundary_only=True):
        if raw in roles:
            true_names = frozenset(roles[raw])
            names = list(ball.cells[i])
            names[j] = 'outside'
            if 'y' in names:
                names[names.index('y')] = 'L' if 'L' in true_names else 'Q'
            sides[true_names] = i, j, names
    merged = R.Triangulation3(ball.tri)
    offset = merged.size()
    merged.insertTriangulation(ball.tri)
    for key, (i, j, names) in sides.items():
        target = frozenset(swap[v] for v in key)
        k, opposite, other = sides[target]
        reflected = tuple(swap.get(v, 'outside') for v in names)
        join((merged.tetrahedron(i), reflected, j),
             (merged.tetrahedron(k + offset), other, opposite))
    assert merged.isValid() and merged.isBall()
    all_faces = list(ball.facets())
    for shift in (0, offset):
        for x in range(length):
            faces = [sides[frozenset(key)][:2] for key in ('UAt', 'UtQ', 'UVQ')]
            for a, b in [('A', 'U'), ('U', 'V')]:
                i, j = next((i, j) for i, j, f in all_faces if f == {a, b, x})
                faces.append((i + shift, j))
            divided = R.Triangulation3(merged)
            for i, j in faces:
                tet = divided.tetrahedron(i)
                assert tet.adjacentTetrahedron(j) is not None
                tet.unjoin(j)
            parts = divided.triangulateComponents()
            assert divided.isValid() and len(parts) == 2 and all(part.isBall() for part in parts)
            # Explicitly inspect both open pieces rather than the topology alone.
            component = lambda i: divided.tetrahedron(i).component().index()
            def shares(needed, start):
                return {component(start + i) for i, cell in enumerate(ball.cells)
                        if all(v in cell for v in needed)}
            first, = shares(('R', 'C', 'D'), 0)
            second = 1 - first
            for position in range(2 * length):
                source, value = divmod(position, length)
                actual = shares((value,), source * offset)
                pivot = x + (length if shift else 0)
                if position == pivot:
                    assert actual == {first, second}
                else:
                    assert actual == ({first} if position < pivot else {second})
            for source in (0, offset):
                rail = shares((length - 1, 'z'), source)
                receipt = shares(('y', 'R'), offset - source)
                assert len(rail) == len(receipt) == 1
                assert (rail == receipt) == (source == 0)
    return 2 * length


def check(length):
    # length ordinary sites strictly between the cone vertex and z.
    line = ['C', *range(length), 'z', 'y']
    cells = [('C', 'R', a, b) for a, b in pairwise(('A', 'U', 'V', 'D', 'A'))]
    for a, b in [('A', 'U'), ('U', 'V')]:
        cells.extend((a, b, x, y) for x, y in pairwise(line))
    ball = NamedBall(cells)
    assert ball.tri.isBall()
    old_terminal = cells.index(('U', 'V', 'z', 'y'))
    ball.layer(('U', 'V', 'y', 'R'), [('U', 'V', 'y'), ('U', 'V', 'R')])
    ball.layer(('U', 'V', 'y', 'R'), [('U', 'R', 'y'), ('V', 'R', 'y')])
    auxiliary = ball.layer(('A', 'U', 'y', 't'), [('A', 'U', 'y')])
    assert ball.cap_boundary_star('U', 'c') == 5
    assert ball.tri.isBall()
    ball.remove([old_terminal, auxiliary])
    assert ball.tri.isValid() and ball.tri.isOrientable() and ball.tri.isBall()
    vertices = defaultdict(set)
    for name, actual in ball.corners():
        vertices[name].add(actual)
    assert {name for name, copies in vertices.items() if len(copies) != 1} == {'y'}
    left, = actual_y_neighbour(ball, 'z')
    right, = actual_y_neighbour(ball, 'R')
    assert vertices['y'] == {left, right} and left != right
    star = {}
    for index, opposite, names in ball.facets(boundary_only=True):
        if 'U' in names:
            star[names - {'U'}] = ball.face_corners(index, opposite).get('y')
    assert star == {frozenset(('V', 'z')): None, frozenset(('z', 'y')): left,
                    frozenset(('A', 'y')): left, frozenset(('A', 't')): None,
                    frozenset(('t', 'y')): right, frozenset(('V', 'y')): right}
    for a, b, exposed in [('A', 'U', 'y'), ('U', 'V', 'z')]:
        (i, _), = [(i, j) for i, j, names in ball.facets(boundary_only=True)
                    if names == {a, b, exposed}]
        root_edge = ball.tri.tetrahedron(i).edge(ball.cells[i].index(a),
                                                ball.cells[i].index(b)).index()
        for x in range(length):
            for j, cell in enumerate(ball.cells):
                if a in cell and b in cell and x in cell:
                    assert ball.tri.tetrahedron(j).edge(cell.index(a), cell.index(b)).index() == root_edge
    z, = vertices['z']
    assert link_distance(ball, 'U', z, right, set()) == 2
    assert link_distance(ball, 'U', z, right, {'V', 'A'}) == length + 3
    return ball.tri.size(), cut_two_donors(ball, length), check_reflected_gluing(ball, length)


if __name__ == '__main__':
    sizes = [(length, check(length)) for length in (1, 2, 4, 8, 20)]
    print(f'Original carrier edges, staggered end, two station copies and link distances verified: {sizes}')
