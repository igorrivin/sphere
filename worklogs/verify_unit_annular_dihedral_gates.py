"""Replay the common Artin word and compute each local annular lift exponent."""

from itertools import combinations, product
from random import Random

from verify_calibrated_dihedral_sphere_covers import action, check, reflection_pairs


def compose(left, right):
    return tuple(left[j] for j in right)


def product_permutation(rows):
    p = tuple(range(len(rows[0])))
    for row in rows:
        p = compose(p, row)
    return p


def component_shapes(rows):
    boundary = product_permutation(rows)
    unseen = set(range(len(boundary)))
    result = []
    while unseen:
        seed = min(unseen)
        component = {seed}
        frontier = [seed]
        while frontier:
            point = frontier.pop()
            for row in rows:
                target = row[point]
                if target not in component:
                    component.add(target)
                    frontier.append(target)
        unseen -= component
        remaining = component.copy()
        degrees = []
        while remaining:
            p = min(remaining)
            length = 0
            while p in remaining:
                remaining.remove(p)
                length += 1
                p = boundary[p]
            degrees.append(length)
        deficits = sum(row[p] > p for p in component for row in rows)
        result.append((component, len(component) - deficits, sorted(degrees)))
    return result


def replay(m, left, selected, k):
    phases = reflection_pairs(m)[:k]
    d = m + len(left)
    raw = [[(u, m+i) for i, u in enumerate(sorted(left))],
           [(i, i+1) for i in range(1, m-1, 2)],
           [(i, i+1) for i in range(0, m-1, 2)]]
    active = [set(phase) & selected for phase in phases]
    raw.extend(active)
    original = [tuple(action(d, matching)) for matching in raw]
    rows = original.copy()
    crossings = 0

    def cross(at, sign):
        nonlocal crossings
        a, b = rows[at:at+2]
        if sign == 1:
            rows[at:at+2] = [compose(compose(a, b), a), a]
        else:
            rows[at:at+2] = [b, compose(compose(b, a), b)]
        crossings += 1

    def twist(at, strands, turns):
        steps = list(range(at, at+strands-1))
        if turns < 0:
            steps.reverse()
        for _ in range(strands*abs(turns)):
            for j in steps:
                cross(j, 1 if turns > 0 else -1)

    passage = []
    for i in range(k):
        if i:
            for j in (i+1, i, i-1):
                cross(j, 1)
                passage.append(j)
            twist(i+1, 2, -1)
        z, b, a, x = rows[i:i+4]
        check(z == original[0] and x == original[i+3], "packet or upcoming X changed")
        check(a == tuple(action(d, phases[i])), "wrong conjugated reflection")
        snapshot = rows.copy()
        cross(i, 1)  # Z,B,A,X becomes B',Z,A,X
        large = component_shapes(rows[i+1:i+4])
        small = component_shapes(rows[i+2:i+4])
        found = set()
        for component, euler, degrees in large:
            if euler == 1:
                check(len(degrees) == 1, "disk boundary count")
                continue
            check(euler == 0 and degrees == [1, 2], "unexpected large component")
            edge = tuple(sorted(p for p in component if p < m))
            inside = [(c, bds) for c, chi, bds in small if c <= component and chi == 0]
            check(inside == [(set(edge), [1, 1])], "unexpected inner annulus")
            exponent = sum(6//l for l in degrees) - sum(4//l for l in inside[0][1])
            check(exponent == 1, "annular mapping class is not a unit twist")
            found.add(edge)
        check(found == active[i], "annular components differ from requested edges")
        twist(i+1, 3, 6)
        twist(i+2, 2, -4)
        cross(i, -1)
        check(rows == snapshot, "local Artin action fails to fix the sheet tuple")
    for j in reversed(passage):
        cross(j, -1)
    twist(1, 2, k-1)
    check(rows == original, "closed word fails to fix sheet tuple")
    check(crossings == 56*k-10, "incorrect number of elementary crossings")


def replay_blocks(m, k, rng):
    r = k//2
    seeds = range((m+7)//8, m//4+1, 5*r)
    # In the current path coordinates the A-fixed slot is m-1.
    a = action(m, [(i, i+1) for i in range(0, m-1, 2)])
    b = action(m, [(i, i+1) for i in range(1, m-1, 2)])
    cycle = compose(a, b)
    slots = [m-1]
    for _ in range(m-1):
        slots.append(cycle[slots[-1]])
    requests = []
    for center in seeds:
        perm = rng.sample(range(r), r)
        requests.extend((center+2*j, -center+2*l, j+l) for j, l in enumerate(perm))
    reserve = 3*m//8
    requests.extend((reserve+i, -reserve+i, i) for i in range(k))
    phases = reflection_pairs(m)[:k]
    left = set()
    edges = set()
    for p, q, phase in requests:
        v, w = slots[p % m], slots[q % m]
        edge = tuple(sorted((v, w)))
        check(edge in phases[phase], "bad arithmetic phase")
        left.add(v)
        edges.add(edge)
    check(len(set().union(*map(set, edges))) == 2*len(requests), "block edges overlap")
    replay(m, left, edges, k)


if __name__ == '__main__':
    m = 5
    left = {0, 2}
    pairs = [edge for edge in combinations(range(m), 2) if len(left & set(edge)) == 1]
    for mask in product((False, True), repeat=len(pairs)):
        replay(m, left, {edge for edge, use in zip(pairs, mask) if use}, m)
    rng = Random(181)
    for m in (7, 9, 13):
        for _ in range(30):
            left = set(rng.sample(range(m), m//2))
            selected = {edge for edge in combinations(range(m), 2)
                        if len(left & set(edge)) == 1 and rng.randrange(2)}
            replay(m, left, selected, rng.randrange(1, m+1))
    for m, k in [(257, 4), (385, 6), (513, 8)]:
        replay_blocks(m, k, rng)
    print('64 exhaustive graphs, 90 random inputs and three sparse block stocks passed')
