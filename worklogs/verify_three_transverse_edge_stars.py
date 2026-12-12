"""Build three transverse stacks, keeping generalized face pairings through every cut."""

from collections import defaultdict
from itertools import combinations, pairwise, product
from math import comb

from verify_edge_star_grid import cell, cycle_edges
from verify_independent_face_port_geometry import Perm4, Triangulation3


def face(tet, side):
    return cell(*(tet[:side] + tet[side + 1:]))


class Table:
    def __init__(self, tetrahedra, paired=None):
        self.tetrahedra = list(tetrahedra)
        self.paired = {} if paired is None else paired
        exposed = defaultdict(list)
        for n, tet in enumerate(self.tetrahedra):
            for i in range(4):
                if (n, i) not in self.paired:
                    exposed[face(tet, i)].append((n, i))
        for ends in exposed.values():
            left, right = ends
            self.paired[left] = right
            self.paired[right] = left

    def native(self):
        result = Triangulation3()
        tetrahedra = [result.newTetrahedron() for _ in self.tetrahedra]
        for (t, i), (u, j) in self.paired.items():
            if (t, i) < (u, j):
                perm = [j if r == i else self.tetrahedra[u].index(self.tetrahedra[t][r])
                        for r in range(4)]
                tetrahedra[t].join(i, tetrahedra[u], Perm4(*perm))
        return result

    def rim(self, flag):
        a, b, x, y = flag
        adj = defaultdict(list)
        for tet in self.tetrahedra:
            if a in tet and b in tet:
                first, second = set(tet) - {a, b}
                adj[first].append(second)
                adj[second].append(first)
        assert all(len(neighbors) == 2 for neighbors in adj.values())
        order = [x, y]
        while True:
            (new,) = set(adj[order[-1]]) - {order[-2]}
            if new == order[0]:
                break
            assert new not in order
            order.append(new)
        assert set(order) == set(adj)
        return order


def stack(letters):
    width = len(letters[0][0].rim(letters[0][1]))
    total = len(letters)
    next_name = width + total + 1
    tetrahedra, pairing, renamings = [], {}, []
    for index, (table, flag) in enumerate(letters):
        a, b = flag[:2]
        old_rim = table.rim(flag)
        assert len(old_rim) == width
        names = dict(zip(old_rim, range(width)))
        names[a], names[b] = width + index, width + index + 1
        for name in sorted(set().union(*table.tetrahedra) - names.keys()):
            names[name] = next_name
            next_name += 1
        renamings.append(names)
        retained = {}
        for n, tet in enumerate(table.tetrahedra):
            if not {a, b} <= set(tet):
                retained[n] = len(tetrahedra)
                tetrahedra.append(tuple(names[v] for v in tet))
        for (n, side), (u, other) in table.paired.items():
            if n in retained and u in retained:
                pairing[retained[n], side] = retained[u], other
    cap = (width, width + total)
    tetrahedra.extend((*cap, i, (i + 1) % width) for i in range(width))
    output = Table(tetrahedra, pairing)
    return output, (*cap, 0, 1), renamings


def stellar(body, simplex, fresh):
    result = set()
    for tet in body:
        if set(simplex) <= set(tet):
            result.update(cell(*(set(tet) - {v}), fresh) for v in simplex)
        else:
            result.add(tet)
    return result


def donor(a, d, bits):
    first = list(range(a))
    second = list(range(a, a + d))
    body = {cell(*e, *f) for e in cycle_edges(first) for f in cycle_edges(second)}
    for i, bit in enumerate(bits, 2):
        body = stellar(body, (i, a + bit), a + d + i)
    switches = sum(x != y for x, y in pairwise(bits))
    assert len(body) == a*d + 4*(a-2) + switches
    result = Table(sorted(body))
    e = (0, 1)
    f, g = (a, a + 1), (a + 3, a + 4)
    assert set(result.rim((*f, *e))) & set(result.rim((*g, *e))) == set(e)
    assert all(len(result.rim((*axis, *e))) == a for axis in (f, g))
    edges = {edge for tet in body for edge in combinations(tet, 2)}
    assert [int((i, a) in edges) for i in range(2, a)] == list(bits)
    return result, (*e, *f)


def spacer(d):
    rim = list(range(d))
    a, b = d, d + 1
    corner = [0, 1, 3, 4]
    outside = []
    for section in ([1, 2, 3], [4, *range(5, d), 0]):
        outside.extend((section[0], x, y) for x, y in pairwise(section[1:]))
    lower = [*outside, (0, 1, 3), (0, 3, 4)]
    upper = [*outside, (1, 3, 4), (1, 4, 0)]
    cells = {cell(a, b, x, y) for x, y in cycle_edges(rim)}
    cells.update(cell(a, *tri) for tri in lower)
    cells.update(cell(b, *tri) for tri in upper)
    cells.add(cell(*corner))
    return Table(sorted(cells)), (a, b, 0, 1)


def make_row(donors, d):
    output, flag, _ = stack([spacer(d), *donors])
    a, b = flag[:2]
    f, g = (0, 1), (3, 4)
    f_rim = output.rim((*f, *g))
    g_rim = output.rim((*g, *f))
    affected = [w for w in g_rim if w in f_rim]
    body = {cell(*tet) for tet in output.tetrahedra}
    assert len(body) == len(output.tetrahedra)
    original = body.copy()
    ordinary_junctions = set(range(d + 2, d + len(donors) + 1))
    bipyramids = []
    for w in sorted(ordinary_junctions):
        triangle = {w, *g}
        first, second = [tet for tet in body if triangle <= set(tet)]
        left, = set(first) - triangle
        right, = set(second) - triangle
        assert not any({left, right} <= set(tet) for tet in body)
        replacement = {cell(left, right, *edge) for edge in combinations(triangle, 2)}
        body = (body - {first, second}) | replacement
        bipyramids.append((left, right, {first, second}))
    exceptions = [w for w in affected if w not in ordinary_junctions]
    fresh = max(max(tet) for tet in body) + 1
    replacements = list(zip(exceptions, range(fresh, fresh + len(exceptions))))
    for w, vertex in replacements:
        body = stellar(body, (*g, w), vertex)
    assert len(body) == len(original) + len(ordinary_junctions) + 4 * len(exceptions)
    repaired = Table(sorted(body))
    assert repaired.rim((*f, *g)) == f_rim
    assert len(repaired.rim((*g, *f))) == len(g_rim) - len(ordinary_junctions)
    assert set(repaired.rim((*g, *f))).isdisjoint(f_rim)
    for w, vertex in reversed(replacements):
        collapse = {cell(*(w if v == vertex else v for v in tet)) for tet in body}
        body = {tet for tet in collapse if len(set(tet)) == 4}
    for left, right, original_pair in reversed(bipyramids):
        old = {tet for tet in body if {left, right} <= set(tet)}
        assert len(old) == 3
        body = (body - old) | original_pair
    assert body == original
    assert len(affected) >= len(donors) + 2 and a in affected and b in affected
    return repaired, (*f, *g)


def decoded_volumes(table, cap_flag, tips):
    rim = table.rim(cap_flag)
    a, b = cap_flag[:2]
    cap_tets = {n for n, tet in enumerate(table.tetrahedra) if a in tet and b in tet}
    faces = defaultdict(list)
    for (t, i), neighbour in table.paired.items():
        if (t, i) < neighbour:
            faces[face(table.tetrahedra[t], i)].append(((t, i), neighbour))
    blocked = set()
    for tip in tips:
        for x, y in cycle_edges(rim):
            (banks,) = faces[cell(tip, x, y)]
            blocked.update(banks)
    parts = []
    unseen = set(range(len(table.tetrahedra))) - cap_tets
    while unseen:
        pending = [unseen.pop()]
        volume = 0
        while pending:
            t = pending.pop()
            volume += 1
            for i in range(4):
                u, _ = table.paired[t, i]
                if (t, i) not in blocked and u in unseen:
                    unseen.remove(u)
                    pending.append(u)
        parts.append(volume + len(rim))
    return sorted(parts)


def main():
    a = d = 6
    pool = defaultdict(list)
    for bits in product(range(2), repeat=a-2):
        switches = sum(x != y for x, y in pairwise(bits))
        pool[switches].append(donor(a, d, bits))
    for switches, stock in pool.items():
        assert len(stock) == 2 * comb(a-3, switches)
    letters = pool[1]
    k, l, t = 2, 3, 2
    columns = []
    for z in range(t):
        rows = [make_row([letters[(i + j + z) % len(letters)] for i in range(k)], d)
                for j in range(l)]
        col, cap, _ = stack(rows)
        n_row = len(rows[0][0].tetrahedra)
        H = len(rows[0][0].rim(rows[0][1]))
        n_col = H + l * (n_row - H)
        assert len(col.tetrahedra) == n_col
        assert decoded_volumes(col, cap, range(H + 1, H + l)) == [n_row] * l
        col_flag = (*cap[2:], *cap[:2])
        columns.append((col, col_flag))
    whole, cap, _ = stack(columns)
    G = len(columns[0][0].rim(columns[0][1]))
    N = G + t * (n_col - G)
    assert len(whole.tetrahedra) == N
    assert decoded_volumes(whole, cap, range(G + 1, G + t)) == [n_col] * t
    native = whole.native()
    assert native.size() == N and native.isValid() and native.isClosed() and native.isOrientable()
    native.simplify()
    assert native.isSphere()
    print(f"{sum(map(len, pool.values()))} clean flag donors, {k} x {l} x {t} array, "
          f"{N} tetrahedra; both transverse seam cuts and Regina sphere recognition passed.")


if __name__ == "__main__":
    main()
