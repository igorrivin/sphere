"""Reset the common wings along one lifted branch edge and check the sheet tree."""

import argparse
from collections import defaultdict
from itertools import combinations, permutations
from math import comb

from verify_cyclic_fresh_spare_chambers import cyclic_cover, prepare_base
from verify_reflected_wing_bridge_strips import strip_reflection
from verify_renewable_midpoint_spares import cross_pair
from verify_simultaneous_wing_restoration import FaceTable, R, edge, require, vertex, vertex_refs


def cycles(tau):
    unused = set(range(len(tau)))
    result = []
    while unused:
        cycle = []
        s = min(unused)
        while s in unused:
            unused.remove(s)
            cycle.append(s)
            s = tau[s]
        require(s == cycle[0], 'Expected a permutation')
        result.append(cycle)
    return result


def components(n, edges):
    groups = [{s} for s in range(n)]
    for a, b in edges:
        join = groups[a] | groups[b]
        for s in join:
            groups[s] = join
    return groups


def legal_resets(tau, receipts, a, b):
    """Cut two outgoing links of one cycle. The two stations must now lie apart."""
    d = len(tau)
    allowed = set()
    for cycle in cycles(tau):
        for s, t in combinations(sorted(cycle), 2):
            # The two old cycle links are removed. Reconnecting their loose ends
            # in two cycles does not change the resulting connected components.
            other = [(u, v) for u, v in enumerate(tau) if u not in (s, t)]
            split = components(d, [*receipts, *other])
            if b not in split[a]:
                allowed.add((s, t))
    return allowed


def branch_flag(base_data):
    base, branch, ears, _, _ = base_data
    tet = base.tetrahedron(ears[0][0])
    return branch[0], branch[1], tuple(branch[2][tet.vertex(k).index()] for k in (0, 1, 2))


def check_native_choices(tri, base_data, tau, receipts, a, b):
    """Return the fork after the gate reflection, and compare every branch pair."""
    base, _, ears, _, _ = base_data
    n, d = base.size(), len(tau)
    after = R.Triangulation3(tri)
    selected = [tuple(s*n+k for k in ear) for s, ear in zip((a, b), ears)]
    cross_pair(after, selected)
    cell, face, roles = branch_flag(base_data)
    branch = [(s*n+cell, face, roles) for s in range(d)]
    actual = {(s, t) for s, t in combinations(range(d), 2)
              if edge(after, branch[s], 0, 1) == edge(after, branch[t], 0, 1)
              and vertex(after, branch[s], 2) != vertex(after, branch[t], 2)}
    predicted = legal_resets(tau, receipts, a, b)
    require(actual == predicted, 'Each native branch reset must agree with the sheet-tree criterion')
    chains = components(d, receipts)
    require(bool(actual) == (b not in chains[a]), 'A legal reset exists exactly between different paths')
    return after, branch, actual


def boundary_words(tri, base_data, cuts, d):
    """Read the six oriented boundary sides of each slit link at O from its real edge orbits."""
    base, branch, ears, _, _ = base_data
    n = base.size()
    ref = branch_flag(base_data)
    O, x, W = (tri.tetrahedron(ref[0]).vertex(k).index() for k in ref[2])
    roles = {k: label for label, ear in zip(('A', 'B'), ears) for k in ear}
    roles[branch[0]] = 'P'
    roles[base.tetrahedron(branch[0]).adjacentTetrahedron(branch[1]).index()] = 'P'
    cases = []
    for fi in cuts:
        for em in tri.triangle(fi).embeddings():
            tet, f = em.simplex(), em.face()
            local = {tet.vertex(j).index(): j for j in range(4) if j != f}
            a, b, c = (local[v] for v in (O, x, W))
            sign = tet.orientation() * R.Perm4(a, b, c, f).sign()
            cases.append((tet.index(), f, a, b, c, sign))
    opened = R.Triangulation3(tri)
    for cell, f, *_ in cases:
        if opened.tetrahedron(cell).adjacentTetrahedron(f) is not None:
            opened.tetrahedron(cell).unjoin(f)
    words = []
    for sheet in range(d):
        following = {}
        marked = None
        for cell, f, a, b, c, sign in cases:
            if cell // n != sheet:
                continue
            tet = opened.tetrahedron(cell)
            tip, wing = tet.edge(a, b).index(), tet.edge(a, c).index()
            left, right = (tip, wing) if sign > 0 else (wing, tip)
            require(left not in following, 'The boundary must have a unique oriented successor')
            role = roles[cell % n]
            following[left] = (right, role)
            if sign > 0 and role == 'P':
                require(tet.edge(a, b).degree() == 2, 'Intrinsic degree-two branch slot')
                marked = left
        require(marked is not None and len(following) == 6, 'Six distinct oriented boundary sides')
        cursor = marked
        word = []
        for _ in range(6):
            cursor, role = following[cursor]
            word.append(role)
        require(cursor == marked, 'One boundary circuit')
        words.append(tuple(word))
    require(len(set(words)) == 1 and words[0] in (tuple('PAABBP'), tuple('PBBAAP')),
            'All chambers must distinguish A and B from P by the same oriented boundary order')
    return words[0]


def verify_readout(tri, base_data, tau, receipts):
    """Recover the sheet balls, the true branch cycles and the undirected receipts."""
    base, branch, ears, _, _ = base_data
    n, d = base.size(), len(tau)
    cell, face, local = branch_flag(base_data)
    reference = tri.tetrahedron(cell)
    O, x, W = (reference.vertex(k).index() for k in local)
    table = FaceTable(tri, vertex_refs(tri))
    by_edge = defaultdict(list)
    for flag in table.lookup((O, x, W)):
        by_edge[table.edge_id(flag, O, x)].append(flag)
    cuts, recovered_branches, recovered_pairs = set(), [], []
    fixed_long = 0
    for axis, flags in by_edge.items():
        degree = tri.edge(axis).degree()
        if degree == 41:
            fixed_long += 1
            require(len(flags) == 1, 'One fixed W station on each old long rail')
            continue
        cuts.update(tri.tetrahedron(f[0]).triangle(f[1]).index() for f in flags)
        sheets = {em.simplex().index() // n for em in tri.edge(axis).embeddings()}
        if degree == 2*len(flags):
            recovered_branches.append(frozenset(sheets))
        else:
            require(degree == 5*len(flags) and len(flags) <= 2, 'Recognise a private or matched ear')
            require(len(sheets) == len(flags), 'Ear uses one sheet or two distinct sheets')
            if len(flags) == 2:
                recovered_pairs.append(frozenset(sheets))
    require(fixed_long == 2*d and len(cuts) == 3*d, 'All mutable triangle pairings found')
    require(set(recovered_branches) == {frozenset(c) for c in cycles(tau)}, 'Recover branch axes')
    require(set(recovered_pairs) == {frozenset(pair) for pair in receipts}, 'Recover cross-sheet edges')
    for s in range(d):
        found = set()
        todo = [s*n]
        while todo:
            k = todo.pop()
            if k in found:
                continue
            found.add(k)
            tet = tri.tetrahedron(k)
            todo.extend(tet.adjacentTetrahedron(f).index() for f in range(4)
                        if tet.triangle(f).index() not in cuts)
        require(found == set(range(s*n, (s+1)*n)), 'Intrinsic cut must recover the whole sheet chart')
    boundary_words(tri, base_data, cuts, d)
    # Read the positive bank of P and its actual negative-bank mate.
    negative = base.tetrahedron(branch[0]).adjacentTetrahedron(branch[1]).index()
    for s, successor in enumerate(tau):
        own = tri.tetrahedron(s*n+cell)
        require(own.adjacentTetrahedron(face).index() == successor*n+negative, 'Physical branch permutation')
    require(tri.size() == 582*d and len(cycles(tau)) == len(receipts)+1, 'Volume and tree rank')


def run(gates, d, all_candidates=True, recognise=False):
    base_data = prepare_base()
    base, branch, _, _, _ = base_data
    tri = cyclic_cover(base, branch, d)
    tau = [(i+1) % d for i in range(d)]
    receipts = []
    verify_readout(tri, base_data, tau, receipts)
    for a, b in gates:
        live_a = set(range(d)) - {u for u, _ in receipts}
        live_b = set(range(d)) - {v for _, v in receipts}
        require(a in live_a and b in live_b, 'A source has one outgoing port; B has one incoming port')
        if all_candidates:
            for u in sorted(live_a):
                for v in sorted(live_b):
                    if (u, v) != (a, b):
                        check_native_choices(tri, base_data, tau, receipts, u, v)
        after, branch_faces, choices = check_native_choices(tri, base_data, tau, receipts, a, b)
        require(choices, 'The requested receipt would close an existing path into a cycle')
        s, t = min(choices)
        strip_reflection(after, [(branch_faces[s], branch_faces[t])])
        tau[s], tau[t] = tau[t], tau[s]
        receipts.append((a, b))
        tri = after
        verify_readout(tri, base_data, tau, receipts)
    if recognise:
        small = R.Triangulation3(tri)
        small.simplify()
        require(small.isSphere(), 'Independent recognition')
    print(f'{d} sheets, {len(receipts)} path joins, {len(cycles(tau))} branch edges, {tri.size()} tetrahedra')


def rooted_state(tau, receipts):
    """Relabel sheets by discovery from sheet zero in the ordered permutation data."""
    successor = dict(receipts)
    predecessor = {b: a for a, b in receipts}
    inverse = {b: a for a, b in enumerate(tau)}
    order = [0]
    names = {0: 0}
    for s in order:
        for neighbour in (tau[s], inverse[s], successor.get(s), predecessor.get(s)):
            if neighbour is not None and neighbour not in names:
                names[neighbour] = len(order)
                order.append(neighbour)
    require(len(order) == len(tau), 'Root must reach every sheet')
    return (tuple(names[tau[s]] for s in order),
            tuple(sorted((names[a], names[b]) for a, b in receipts)))


def verify_counts(d):
    """Generate every legal rooted state, merging simultaneous sheet relabellings."""
    initial = tuple(range(1, d)) + (0,)
    states = {rooted_state(initial, ())}
    counts = []
    for r in range(d):
        counts.append(len(states))
        expected = d * comb(d-1, r) * comb(2*d-r-1, r)
        require(len(states) * (r+1) * (d-r) == expected, 'Rooted tree formula at each number of joins')
        if r == d-1:
            break
        next_states = set()
        for tau, receipts in states:
            used_sources = {a for a, _ in receipts}
            used_targets = {b for _, b in receipts}
            for a in set(range(d)) - used_sources:
                for b in set(range(d)) - used_targets:
                    for i, j in legal_resets(tau, receipts, a, b):
                        updated = list(tau)
                        updated[i], updated[j] = updated[j], updated[i]
                        next_states.add(rooted_state(updated, (*receipts, (a, b))))
        states = next_states
    print(f'{d} sheets, rooted counts by number of joins: {counts}')


def check_meridian_circles(tri, base_data, tau):
    """Each true branch edge carries the meridian of exactly its cyclic list of sheets."""
    base = base_data[0]
    n = base.size()
    cell, face, (O, x, _) = branch_flag(base_data)
    for cycle in cycles(tau):
        tetrahedron = tri.tetrahedron(n*cycle[0]+cell)
        axis = tetrahedron.edge(O, x)
        # A small meridian at an interior point crosses one arc per tetrahedral sector.
        sectors = [em.simplex().index() // n for em in axis.embeddings()]
        expected = [s for s in cycle for _ in range(2)]
        require(len(sectors) == len(expected), 'Exactly two meridian sectors per sheet')
        require(any(sectors == word[i:]+word[:i] for word in (expected, expected[::-1])
                    for i in range(len(word))), 'Meridian follows the cyclic sheet order')
        for s in cycle:
            flag = tri.tetrahedron(n*s+cell)
            require(flag.edge(O, x).index() == axis.index(), 'Physical branch edge of the P face')
            require(len({flag.triangle(face).edge(j).index() for j in range(3)}) == 3,
                    'The triangle boundary uses its branch edge precisely once')


def verify_guarded(d=8, order=(0, 6, 2, 4)):
    """Peel a previously untouched even target using its two original adjacent branch slots."""
    require(d >= 4 and d % 2 == 0 and sorted(order) == list(range(0, d, 2)),
            'The order must list every even sheet exactly once')
    base_data = prepare_base()
    base, branch = base_data[:2]
    tri = cyclic_cover(base, branch, d)
    tau = [(i+1) % d for i in range(d)]
    receipts = []
    check_meridian_circles(tri, base_data, tau)
    for a, b in zip(order, order[1:]):
        left, right = (b-1) % d, b
        require((tau[left], tau[right]) == (b, (b+1) % d), 'Both original seams survive')
        after, faces, choices = check_native_choices(tri, base_data, tau, receipts, a, b)
        require(tuple(sorted((left, right))) in choices, 'The two original gates straddle the job')
        strip_reflection(after, [(faces[left], faces[right])])
        tau[left], tau[right] = tau[right], tau[left]
        receipts.append((a, b))
        tri = after
        require(tau[b] == b, 'The isolated target has its own two-sector meridian')
        verify_readout(tri, base_data, tau, receipts)
        check_meridian_circles(tri, base_data, tau)
    # The fixed odd identities can be retained: relabel only the isolated even sheets
    # by their ranks along the receipt path. Every order then gives the same table.
    def ordered_data(sequence):
        branch_order = [(s+1) % d for s in range(d)]
        for b in sequence[1:]:
            left = (b-1) % d
            branch_order[left], branch_order[b] = branch_order[b], branch_order[left]
        names = list(range(d))
        for old, new in zip(sequence, order):
            names[old] = new
        return (sorted((names[s], names[t]) for s, t in enumerate(branch_order)),
                [(names[a], names[b]) for a, b in zip(sequence, sequence[1:])])
    reference = ordered_data(order)
    for rest in permutations(order[1:]):
        require(ordered_data((order[0], *rest)) == reference, 'All fixed-start schedules coalesce')
    print(f'Guarded order {order}, {len(cycles(tau))} disjoint meridian circles, {tri.size()} tetrahedra')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--recognise', action='store_true')
    parser.add_argument('--guarded', action='store_true', help='Also verify the original-slot guarded schedule')
    args = parser.parse_args()
    for degree in range(1, 7):
        verify_counts(degree)
    run([(0, 2), (2, 1)], 3, recognise=args.recognise)
    run([(0, 3), (1, 4), (3, 1), (4, 2)], 5)
    if args.guarded:
        verify_guarded()
