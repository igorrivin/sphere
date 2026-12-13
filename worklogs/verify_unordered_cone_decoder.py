"""Decode matched slots from the final facet pairings and a finite palette of marks.

Local corner 3 is the cone apex and is opposite each marked original ear face.
The ear's remaining corner order is O, x, W. The decoder does not use cell
descriptions, construction time, bridge paths, or receiver reset flags.
"""

import argparse
from collections import deque
from itertools import combinations


def compose(left, right):
    return tuple(left[i] for i in right)


def inverse(permutation):
    return tuple(permutation.index(i) for i in range(4))


def facet_table(tri):
    return {
        (cell.index(), face): (
            cell.adjacentTetrahedron(face).index(),
            tuple(cell.adjacentGluing(face)[i] for i in range(4)),
        )
        for cell in tri.tetrahedra()
        for face in range(4)
    }


def corner_classes(table, size):
    """Physical vertices or edges, computed even for an intermediate pseudocomplex."""
    parents = {}

    def root(a):
        parents.setdefault(a, a)
        while a != parents[a]:
            parents[a] = parents[parents[a]]
            a = parents[a]
        return a

    for (a, face), (b, perm) in table.items():
        if (a, face) > (b, perm[face]):
            continue
        for corners in combinations((i for i in range(4) if i != face), size):
            first = root((a, *corners))
            second = root((b, *sorted(perm[i] for i in corners)))
            if first != second:
                parents[first] = second
    return {k: root(k) for k in parents}


def ready_shell(table, ear, cone_cells, caps):
    """Root the two cone-link spheres and extend the source triangle identification."""
    a, b = ear
    left, p = table[a, 3]
    right, q = table[b, 3]
    assert {left, right} <= cone_cells and p[3] == q[3] == 3
    pending = deque([(left, right, compose(q, inverse(p)))])
    matched = {}
    while pending:
        left, right, perm = pending.popleft()
        if left in matched:
            assert matched[left] == (right, perm)
            continue
        assert (left in caps) == (right in caps)
        matched[left] = right, perm
        for face in range(3):
            u, p = table[left, face]
            v, q = table[right, perm[face]]
            if not ({u, v} <= cone_cells and p[3] == q[3] == 3):
                return None
            pending.append((u, v, compose(q, compose(perm, inverse(p)))))
    first = set(matched)
    second = {v for v, _ in matched.values()}
    assert len(first) == len(second) and first.isdisjoint(second)
    assert len(first & caps) == len(second & caps) == 2
    for group in (first, second):
        for v in group & caps:
            other, perm = table[v, 3]
            if other not in group & caps or perm[3] != 3:
                return None
    return matched


def exterior_target(table, shell, caps, target_halves):
    """The two original target faces cannot be touched by another job."""
    target = []
    for left, (right, _) in shell.items():
        if left in caps:
            continue
        a, p = table[left, 3]
        b, q = table[right, 3]
        if a in target_halves and p[3] == 3:
            assert b in target_halves and q[3] == 3
            target.append((a, b))
    result, = target
    return result


def smooth_shell(table, shell, caps):
    """Follow successive facet pairings through all the discarded outer ports."""
    removed = set(shell) | {b for b, _ in shell.values()}
    through = {}
    for a, (b, perm) in shell.items():
        if a not in caps:
            through[a] = b, perm
            through[b] = a, inverse(perm)
    updates = {}
    for cell in through:
        start, p = table[cell, 3]
        if start in removed:
            continue
        start_face = p[3]
        cell_at, entry = table[start, start_face]
        visited = set()
        while cell_at in removed:
            assert cell_at in through and cell_at not in visited
            visited.add(cell_at)
            opposite, surgery = through[cell_at]
            cell_at, exit_perm = table[opposite, 3]
            entry = compose(exit_perm, compose(surgery, entry))
        updates[start, start_face] = cell_at, entry
    for (a, f), (b, p) in updates.items():
        assert updates[b, p[f]] == (a, inverse(p))
    for v in removed:
        for f in range(4):
            del table[v, f]
    table.update(updates)


def decode_history(table, clock, source_halves, target_halves, cone_cells, cap_cells,
                   reverse_priority=False):
    """Return target rank per increasing source and the order discovered by peeling.

    table maps (tetrahedron, omitted corner) to (other tetrahedron, permutation).
    clock lists the marked original vertex occurrences around the final rooted
    and oriented numerical edge. Sources occupy the upper half of that order.
    The remaining four arguments are *unlabelled sets* of tetrahedra. Numbering
    tetrahedra arbitrarily preserves the result. The input table is not modified.
    """
    table = dict(table)
    slots, rem = divmod(len(clock), 2)
    assert rem == 0 and slots > 0
    vertices = corner_classes(table, 1)
    edges = corner_classes(table, 2)
    pending = {}
    for source, mark in enumerate(clock[slots:]):
        anchors = [k for k in source_halves if vertices[k, 3] == vertices[mark]]
        assert anchors
        ridge = edges[anchors[0], 0, 1]
        ear = tuple(k for k in source_halves if edges[k, 0, 1] == ridge)
        assert len(ear) == 2
        pending[source] = ear
    assert len({k for ear in pending.values() for k in ear}) == 2 * slots
    saved, order = {}, []
    while pending:
        for source in sorted(pending, reverse=reverse_priority):
            shell = ready_shell(table, pending[source], cone_cells, cap_cells)
            if shell is None:
                continue
            saved[source] = exterior_target(table, shell, cap_cells, target_halves)
            smooth_shell(table, shell, cap_cells)
            del pending[source]
            order.append(source)
            break
        else:
            raise ValueError('No complete pair of marked cones is available')
    vertices = corner_classes(table, 1)
    labels = {vertices[v]: i for i, v in enumerate(clock)}
    assert len(labels) == len(clock)
    matching = []
    for source in range(slots):
        names = {labels[vertices[k, 3]] for k in saved[source] if vertices[k, 3] in labels}
        value, = names
        matching.append(value)
    assert sorted(matching) == list(range(slots))
    return matching, order


def verify(permutation, source_order):
    from verify_coned_socket_history import build_history

    history = build_history(permutation, source_order=source_order)
    data = (facet_table(history.tri), history.clock, history.source_halves,
            history.target_halves, history.cone_cells, history.cap_cells)
    asc = decode_history(*data)
    desc = decode_history(*data, reverse_priority=True)
    assert asc[0] == desc[0] == permutation
    print(f'decoded {asc[0]}, increasing-priority order {asc[1]}, decreasing-priority order {desc[1]}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('permutation', nargs='*', type=int, default=[1, 0, 3, 4, 2])
    parser.add_argument('--source-order', nargs='+', type=int)
    opts = parser.parse_args()
    verify(opts.permutation, opts.source_order)
