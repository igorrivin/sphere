"""Check the original carrier and both copies of a split station after two shellings."""

from collections import defaultdict, deque
from itertools import combinations, pairwise, product

from regina import engine as R

from verify_independent_book_page_cuts import add_boundary_prism, assemble_cells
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


def socket_faces(ball):
    # The symbols in each face role refer to true vertices at the end hexagon.
    roles = {frozenset(raw): actual for raw, actual in
             [('UVz', 'UVz'), ('Uzy', 'UzL'), ('AUy', 'AUL'),
              ('UAt', 'UAt'), ('Uty', 'UtQ'), ('UVy', 'UVQ')]}
    sides = {}
    for i, j, raw in ball.facets(boundary_only=True):
        if raw in roles:
            true_names = frozenset(roles[raw])
            names = list(ball.cells[i])
            names[j] = 'outside'
            if 'y' in names:
                names[names.index('y')] = 'L' if 'L' in true_names else 'Q'
            sides[true_names] = i, j, names
    return sides


def reflect_sockets(merged, sides, first, second):
    swap = {'A': 'A', 'U': 'U', 'V': 'V', 'z': 'Q', 'Q': 'z', 'L': 't', 't': 'L'}
    for key, (i, j, names) in sides.items():
        target = frozenset(swap[v] for v in key)
        k, opposite, other = sides[target]
        reflected = tuple(swap.get(v, 'outside') for v in names)
        join((merged.tetrahedron(i + first), reflected, j),
             (merged.tetrahedron(k + second), other, opposite))


def check_reflected_gluing(ball, length):
    sides = socket_faces(ball)
    merged = R.Triangulation3(ball.tri)
    offset = merged.size()
    merged.insertTriangulation(ball.tri)
    reflect_sockets(merged, sides, 0, offset)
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


def build_and_check(length):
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
    return ball


def join_half_socket_prism(tri, sides, start):
    facets = defaultdict(list)
    roles = ('A', 'U', 'V', 'p', 'q')
    maps = [{'z': 'p', 'L': 'q'}, {'Q': 'p', 't': 'q'}]
    for level, names in enumerate((('UVz', 'UzL', 'AUL'), ('UVQ', 'UtQ', 'UAt'))):
        for face in names:
            i, j, labels = sides[frozenset(face)]
            assert tri.tetrahedron(start + i).adjacentTetrahedron(j) is None
            names_at_end = [(level, maps[level].get(label, label)) for label in labels]
            key = frozenset(names_at_end[k] for k in range(4) if k != j)
            facets[key].append((tri.tetrahedron(start + i), names_at_end, j))
    for template in ('UVp', 'Upq', 'AUq'):
        a, b, c = sorted(template, key=roles.index)
        bottom = tuple((0, s) for s in (a, b, c))
        top = tuple((1, s) for s in (a, b, c))
        for cell in [(*bottom, top[2]), (bottom[0], bottom[1], top[1], top[2]),
                     (bottom[0], *top)]:
            tetrahedron = tri.newTetrahedron()
            for j in range(4):
                key = frozenset(cell[:j]+cell[j+1:])
                facets[key].append((tetrahedron, cell, j))
    for entries in facets.values():
        if len(entries) == 2:
            join(*entries)
        else:
            assert len(entries) == 1


def return_source_prisms(unit, donor, sides, width, length, count):
    faces = list(unit.facets())
    tests = 0
    for choices in product(range(length), repeat=count):
        divided = R.Triangulation3(donor)
        for i, x in enumerate(choices):
            for a, b in [('A', 'U'), ('U', 'V')]:
                k, face = next((k, s) for k, s, names in faces if names == {a, b, x})
                divided.tetrahedron(i * width + k).unjoin(face)
        assert divided.countComponents() == count + 1
        for i in range(count):
            join_half_socket_prism(divided, sides, i * width)
            assert divided.isValid() and divided.countComponents() == count-i
        assert divided.isBall() and divided.size() == donor.size() + 9*count
        tests += 1
    return tests


def separate_socket_cuts(length, count, all_roots=False):
    unit = build_and_check(length)
    donor = R.Triangulation3(unit.tri)
    width = unit.tri.size()
    # Boundary-connect the separate local charts away from their moving pages.
    for _ in range(1, count):
        donor.insertTriangulation(unit.tri)
    def window(names, start):
        key = frozenset(names)
        (i, j), = [(i, j) for i, j, face in unit.facets(boundary_only=True) if face == key]
        return i + start, j, tuple(unit.cells[i].index(label) for label in names)
    for i in range(1, count):
        add_boundary_prism(donor, window('ACD', (i-1) * width), window('VCD', i * width))
    assert donor.isBall()
    merged = R.Triangulation3(donor)
    across = donor.size()
    merged.insertTriangulation(donor)
    sides = socket_faces(unit)
    for i in range(count):
        reflect_sockets(merged, sides, i * width, across + i * width)
    assert merged.isValid() and merged.isOrientable()
    assert merged.boundaryComponent(0).eulerChar() == 2 - 2 * (count-1)
    faces = list(unit.facets())
    if all_roots:
        return (all_source_roots(unit, merged, sides, width, across, length, count),
                return_source_prisms(unit, donor, sides, width, length, count))
    tests = 0
    for choices in product(range(2 * length), repeat=count):
        divided = R.Triangulation3(merged)
        for i, value in enumerate(choices):
            source, site = divmod(value, length)
            start = i * width + source * across
            for key in ('UAt', 'UtQ', 'UVQ'):
                j, k, _ = sides[frozenset(key)]
                divided.tetrahedron(start + j).unjoin(k)
            for a, b in [('A', 'U'), ('U', 'V')]:
                j, k = next((j, k) for j, k, f in faces if f == {a, b, site})
                divided.tetrahedron(start + j).unjoin(k)
        pieces = divided.triangulateComponents()
        assert divided.isValid() and len(pieces) == 2 and all(piece.isBall() for piece in pieces)
        first = divided.tetrahedron(0).component().index()
        for i, value in enumerate(choices):
            source, site = divmod(value, length)
            for side in range(2):
                for j in range(length):
                    actual = {divided.tetrahedron(i * width + across * side + k).component().index()
                              for k, names in enumerate(unit.cells) if j in names}
                    if side == source and j == site:
                        assert actual == {0, 1}
                    elif side == source and j > site:
                        assert actual == {first if 1-side == 0 else 1-first}
                    else:
                        assert actual == {first if side == 0 else 1-first}
        tests += 1
    return tests


def all_source_roots(unit, merged, sides, width, across, length, count):
    # The native unit inputs have a star of source chambers. Every leaf is
    # also tried as the root, changing which fan remains glued at its edge.
    faces = list(unit.facets())
    results = 0
    for choices in product(range(length), repeat=count):
        for root in range(-1, count):
            divided = R.Triangulation3(merged)
            for i, x in enumerate(choices):
                selected = ('UVz', 'UzL', 'AUL') if i == root else ('UAt', 'UtQ', 'UVQ')
                for key in selected:
                    k, side, _ = sides[frozenset(key)]
                    divided.tetrahedron(i * width + k).unjoin(side)
                for a, b in [('A', 'U'), ('U', 'V')]:
                    k, face = next((k, j) for k, j, names in faces if names == {a, b, x})
                    divided.tetrahedron(i * width + k).unjoin(face)
            pieces = divided.triangulateComponents()
            assert divided.isValid() and len(pieces) == 2 and all(piece.isBall() for piece in pieces)
            for i, x in enumerate(choices):
                start = width * i
                for a, b in [('A', 'U'), ('U', 'V')]:
                    def stock_edges(side, site):
                        return {divided.tetrahedron(start + side*across + k).edge(
                                    cell.index(a), cell.index(b)).index()
                                for k, cell in enumerate(unit.cells)
                                if a in cell and b in cell and site in cell}
                    other = set.union(*(stock_edges(1, j) for j in range(length)))
                    assert len(other) == 1
                    cut = stock_edges(0, x)
                    assert len(cut) == 2 and other <= cut
                    for j in range(length):
                        if j == x:
                            continue
                        occurs_with_other_donor = (j < x) if i == root else (j > x)
                        assert stock_edges(0, j) == (other if occurs_with_other_donor else cut-other)
            results += 1
    return results


if __name__ == '__main__':
    for length in (1, 2, 4, 8, 20):
        ball = build_and_check(length)
        direct = cut_two_donors(ball, length)
        reflected = check_reflected_gluing(ball, length)
        print(f'{length} interior stations, {ball.tri.size()} tetrahedra, '
              f'{direct} direct and {reflected} reflected cuts')
    print(f'{separate_socket_cuts(2, 3)} independent rank vectors on three reflected sockets')
    roots, returns = separate_socket_cuts(3, 3, True)
    print(f'{roots} one-source tests with rooted dual trees and {returns} full source-prism returns')
