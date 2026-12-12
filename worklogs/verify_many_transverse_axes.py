"""Native four-axis sphere, simultaneous clean links, and seams at all levels."""

from collections import Counter
from itertools import combinations, pairwise, product
from math import comb

from verify_edge_star_grid import cell, cycle_edges
from verify_three_transverse_edge_stars import Table, decoded_volumes, face, stack, stellar


def patch(table, indices, replacement):
    """Retain all old outside pairings, even if an outside face has parallel copies."""
    inside = set(indices)
    keep = [i for i in range(len(table.tetrahedra)) if i not in inside]
    reindex = {old: new for new, old in enumerate(keep)}
    initial = len(keep)
    cells = [table.tetrahedra[i] for i in keep] + list(replacement)
    interfaces = {}
    for i in inside:
        for j in range(4):
            t, u = table.paired[i, j]
            if t not in inside:
                key = face(table.tetrahedra[i], j)
                assert key not in interfaces
                interfaces[key] = reindex[t], u
    pair = {(reindex[t], i): (reindex[u], j)
            for (t, i), (u, j) in table.paired.items() if t in reindex and u in reindex}
    for i in range(initial, len(cells)):
        for j in range(4):
            if (other := interfaces.pop(face(cells[i], j), None)) is not None:
                pair[i, j] = other
                pair[other] = i, j
    assert not interfaces
    return Table(cells, pair)


def change_site(table, axis, site, fresh, shorten, parallels=None):
    triangle = {*axis, site}
    old = [i for i, t in enumerate(table.tetrahedra) if triangle <= set(t)]
    assert len(old) == 2
    if shorten:
        left, right = [next(iter(set(table.tetrahedra[i]) - triangle)) for i in old]
        if any({left, right} <= set(tet) for tet in table.tetrahedra):
            assert parallels is not None
            parallels.append((left, right))
        replacement = [cell(left, right, *edge) for edge in combinations(triangle, 2)]
    else:
        replacement = [cell(*(set(table.tetrahedra[i]) - {v}), fresh) for i in old for v in triangle]
    return patch(table, old, replacement)


def spacer(width, axes):
    all_rim = list(range(width))
    # The artificial closing edge of the old axis link is unselected.
    selected = {frozenset(e) for e in axes}
    start = next(j for j in all_rim if frozenset(((j-1) % width, j)) not in selected)
    circle = [width, width+1] + all_rim[start:] + all_rim[:start]
    body = {cell(*e, *f) for e, f in combinations(cycle_edges(circle), 2) if set(e).isdisjoint(f)}
    fresh = width+2
    for a, b in combinations(axes[1:], 2):
        for x, y in product(a, b):
            body = stellar(body, (x, y), fresh)
            fresh += 1
    for j, axis in enumerate(axes):
        allowed = {x for f in axes[1:] for x in f} if j == 0 else set(axes[0])
        link = set().union(*(set(t) - set(axis) for t in body if set(axis) <= set(t)))
        for x in sorted((link & set(all_rim)) - allowed):
            body = stellar(body, (*axis, x), fresh)
            fresh += 1
    return Table(sorted(body)), (width, width+1, 0, 1)


def seed(bits, a=5, d=9):
    A, C = list(range(a)), list(range(a, a+d))
    axes = [(a+j, a+j+1) for j in (0, 3, 6)]
    body = {cell(*x, *y) for x in cycle_edges(A) for y in cycle_edges(C)}
    fresh = a+d
    for axis, row in zip(axes[1:], bits):
        for x, side in enumerate(row, 2):
            body = stellar(body, (x, axis[side]), fresh)
            fresh += 1
    changes = sum(x != y for row in bits for x, y in pairwise(row))
    assert len(body) == a*d + 4*(len(axes)-1)*(a-2) + changes
    edges = {cell(*e) for tet in body for e in combinations(tet, 2)}
    for axis, row in zip(axes[1:], bits):
        assert [int((x, axis[0]) in edges) for x in range(2, a)] == list(row)
    table = Table(sorted(body))
    return table, (0, 1), axes


def check_ready(table, axis, future, allow_sharing=False):
    all_faces = Counter(face(table.tetrahedra[i], j) for (i, j), u in table.paired.items() if (i, j) < u)
    edges = {tuple(sorted(e)) for tet in table.tetrahedra for e in combinations(tet, 2)}
    for a, b in combinations(future, 2):
        assert all(tuple(sorted((x, y))) not in edges for x, y in product(a, b))
    rims = [table.rim((*axis, *future[0]))]
    rims += [table.rim((*f, *axis)) for f in future]
    for e, rim in zip([axis, *future], rims):
        assert all(all_faces[cell(v, x, y)] == 1 for v in e for x, y in cycle_edges(rim))
    assert all(set(rims[0]).isdisjoint(r) for r in rims[1:])
    if not allow_sharing:
        assert all(set(a) & set(b) == set(axis) for a, b in combinations(rims[1:], 2))


def restore_ears(table, f, pivot, guards, old_ends):
    """Restore each polygon through its actual rim edge, also for parallel edges."""
    cycle = table.rim((*f, *pivot))
    left, right = guards
    start = cycle.index(left)
    arc = cycle[start:] + cycle[:start]
    if any(v in pivot for v in arc[:arc.index(right)]):
        arc = [arc[0], *reversed(arc[1:])]
    arc = arc[:arc.index(right)+1]
    pending = list(pairwise(arc))
    while pending:
        y, z = pending.pop()
        first, = [i for i, tet in enumerate(table.tetrahedra) if set(tet) == {*f, y, z}]
        visit, cluster = [first], {first}
        while visit:
            t = visit.pop()
            for i, v in enumerate(table.tetrahedra[t]):
                if v not in (y, z):
                    neighbour, _ = table.paired[t, i]
                    if neighbour not in cluster:
                        cluster.add(neighbour)
                        visit.append(neighbour)
        tetrahedra = [set(table.tetrahedra[t]) for t in cluster]
        extra = set().union(*tetrahedra) - {y, z, *f}
        if len(cluster) != 3 or len(extra) != 1:
            continue
        x, = extra
        if x in old_ends:
            continue
        assert {cell(y, z, *e) for e in combinations([*f, x], 2)} == {cell(*t) for t in tetrahedra}
        table = patch(table, cluster, [cell(*f, x, y), cell(*f, x, z)])
        pending.extend([(y, x), (x, z)])
    return table


def layer(letters, first=False, removed_private=None, parallels=None):
    table, axis, future = letters[0]
    rim = table.rim((*axis, *future[0]))
    mapped = [tuple(rim.index(v) for v in f) for f in future]
    for donor in letters:
        check_ready(*donor, allow_sharing=removed_private is not None)
    bridge = [spacer(len(rim), mapped)] if len(future) >= 2 else []
    ingredients = bridge + [(t, (*e, *g[0])) for t, e, g in letters]
    output, cap, renamings = stack(ingredients)
    count = len(ingredients)
    axis_degree = len(rim)
    assert decoded_volumes(output, cap, range(axis_degree+1, axis_degree+count)) == sorted(
        len(t.tetrahedra) for t, _ in ingredients)
    if len(mapped) == 1:
        return output, mapped[0], cap
    pivot, later = mapped[0], mapped[1:]
    ordinary_tips = set(range(axis_degree+2, axis_degree+count))
    fresh = max(max(tet) for tet in output.tetrahedra)+1
    private_sites = set()
    if removed_private is not None:
        assert first and bridge
        for (donor, e, axes), names in zip(letters, renamings[1:]):
            for g in axes:
                private_sites.update(names[x] for x in donor.rim((*g, *e)) if x not in e)
    stellar_only = output
    decoders = []
    old_ends = (axis_degree+1, axis_degree+count)
    occupied = set(output.rim((*pivot, *later[0])))
    for f in later:
        sites = output.rim((*f, *pivot))
        cuts = [x for x in sites if x in occupied and x not in pivot]
        ears = ordinary_tips | private_sites if first else set()
        guards = {}
        for x in cuts:
            if x not in ears:
                output = change_site(output, f, x, fresh, False)
                if removed_private is not None:
                    stellar_only = change_site(stellar_only, f, x, fresh, False)
                    if x in old_ends:
                        guards[x] = fresh
                fresh += 1
        if removed_private is not None:
            decoders.append((f, [guards[x] for x in old_ends]))
        order = cuts
        if removed_private is not None:
            start = sites.index(old_ends[0])
            order = sites[start:] + sites[:start]
            if any(v in pivot for v in order[:order.index(old_ends[1])]):
                order = [order[0], *reversed(order[1:])]
            order = [x for x in order[:order.index(old_ends[1])] if x in cuts]
        if parallels is not None:
            # Choose the same interior ear first on two differently named axes.
            interior = {x for i, x in enumerate(sites) if sites[i-1] in private_sites
                        and sites[(i+1) % len(sites)] in private_sites}
            eligible = sorted(interior & set(order) & ears)
            order = eligible + [x for x in order if x not in eligible]
        for x in order:
            if x in ears:
                output = change_site(output, f, x, fresh, True, parallels)
                if x in private_sites:
                    removed_private.append((f, x))
        occupied.update(output.rim((*f, *pivot)))
    check_ready(output, pivot, later)
    if removed_private is not None:
        decoded = output
        for f, guards in reversed(decoders):
            decoded = restore_ears(decoded, f, pivot, guards, set(old_ends))
        body = {cell(*tet) for tet in decoded.tetrahedra}
        assert len(body) == len(decoded.tetrahedra)
        assert body == {cell(*tet) for tet in stellar_only.tetrahedra}
    return output, pivot, later


def arbitrary_owner_row(letter, count, phases):
    donor, e, axes = letter
    width = len(donor.rim((*e, *axes[0])))
    source_rim = donor.rim((*e, *axes[0]))
    mapped = [tuple(source_rim.index(v) for v in f) for f in axes]
    bridge = spacer(width, mapped)
    raw, _, naming = stack([bridge] + [(donor, (*e, *axes[0]))] * count)
    old_ends = width+1, width+count+1
    private = {names[x] for names in naming[1:] for a in axes
               for x in donor.rim((*a, *e)) if x not in e}
    named = sorted(private | set(range(old_ends[0]+1, old_ends[1])))
    # The test datum starts with every site on all three axes.
    owners = {x: (i + phases[i % len(phases)]) % len(axes) for i, x in enumerate(named)}
    body = raw
    exceptions_only = raw
    fresh = max(max(t) for t in body.tetrahedra) + 1
    decoders, parallels = [], []
    old_occurrences = [set(raw.rim((*f, *(mapped[0] if i else mapped[1]))))
                       for i, f in enumerate(mapped)]
    for i, f in enumerate(mapped):
        reference = mapped[0] if i else mapped[1]
        keep = set().union(*old_occurrences[:i])
        guards = {}
        for x in raw.rim((*f, *reference)):
            if x in owners:
                continue
            if x not in old_ends and (x not in keep or x in mapped[0]):
                continue
            body = change_site(body, f, x, fresh, False)
            exceptions_only = change_site(exceptions_only, f, x, fresh, False)
            if x in old_ends:
                guards[x] = fresh
            fresh += 1
        # Each cut is legal in the native face table, even when endpoint pairs recur.
        for x in named:
            if i != owners[x]:
                body = change_site(body, f, x, fresh, True, parallels)
        decoders.append((f, reference, [guards[x] for x in old_ends]))
    check_ready(body, mapped[0], mapped[1:])
    remaining = [set(body.rim((*f, *ref))) for f, ref, _ in decoders]
    actual = {x: next(i for i, r in enumerate(remaining) if x in r) for x in named}
    assert actual == owners
    decoded = body
    for f, reference, guards in reversed(decoders):
        decoded = restore_ears(decoded, f, reference, guards, set(old_ends))
    old = {cell(*t) for t in exceptions_only.tetrahedra}
    assert old == {cell(*t) for t in decoded.tetrahedra} and len(old) == len(decoded.tetrahedra)
    return body, mapped[0], mapped[1:]


def main():
    options = list(product((0, 1), repeat=3))
    pool = [seed(bits) for bits in product(options, repeat=2)
            if sum(a != b for row in bits for a, b in pairwise(row)) == 2]
    assert len(pool) == 4 * comb(4, 2)
    rows = [layer([pool[i], pool[i+1]], first=True) for i in (0, 2)]
    columns = [layer(rows), layer(rows[::-1])]
    slabs = [layer(columns), layer(columns[::-1])]
    tuples = [(t, (*axis, *cap[:2])) for t, axis, cap in slabs]
    output, cap, _ = stack(tuples)
    width = len(output.rim(cap))
    assert decoded_volumes(output, cap, [width+1]) == sorted(len(t.tetrahedra) for t, _ in tuples)
    native = output.native()
    assert native.isValid() and native.isClosed() and native.isOrientable() and native.isConnected()
    size = native.size()
    native.simplify()
    assert native.isSphere()
    print(f"{len(pool)} donors, four successive axes, {size} tetrahedra; cone faces, native cuts and S³ checked")

    A, C = list(range(5)), list(range(5, 14))
    joined = {cell(*e, *f) for e in cycle_edges(A) for f in cycle_edges(C)}
    overlapping = Table(sorted(joined)), (0, 1), [(5, 6), (8, 9), (11, 12)]
    removed = []
    row = layer([overlapping] * 3, first=True, removed_private=removed, parallels=(parallels := []))
    assert parallels
    assert len(removed) == 2 * (len(A) - 2) * 3
    for runs in [[2], [3], [2, 4], [2, 3]]:
        partial = joined
        for i, x in enumerate(runs):
            partial = stellar(partial, (x, 5), 20+i)
        mixed = Table(sorted(partial)), overlapping[1], overlapping[2]
        decoded = []
        layer([overlapping, mixed, overlapping], first=True, removed_private=decoded)
    for phases in product(range(3), repeat=2):
        owner_row = arbitrary_owner_row(overlapping, 2, phases)
    owner_column = layer([owner_row] * 2)
    owner_slab = layer([owner_column] * 2)
    sample, active, old_cap = owner_slab
    owner_final, _, _ = stack([(sample, (*active, *old_cap[:2]))] * 2)
    owner_native = owner_final.native()
    assert owner_native.isValid() and owner_native.isClosed()
    owner_native.simplify()
    assert owner_native.isSphere()
    print(f"9 ownership patterns, all three axes pruned, {len(owner_final.tetrahedra)}-tetrahedron S³")
    column = layer([row] * 2)
    slab = layer([column] * 2)
    t, axis, old_cap = slab
    final, flag, _ = stack([(t, (*axis, *old_cap[:2]))] * 2)
    assert decoded_volumes(final, flag, [len(final.rim(flag)) + 1]) == [len(t.tetrahedra)] * 2
    native = final.native()
    assert native.isValid() and native.isClosed() and native.isOrientable() and native.isConnected()
    native.simplify()
    assert native.isSphere()
    print(f"Full private sharing, {len(removed)} private ear moves, {len(parallels)} parallel diagonals, "
          f"{len(final.tetrahedra)} tetrahedra through four axes; native S³ checked")


if __name__ == "__main__":
    main()
