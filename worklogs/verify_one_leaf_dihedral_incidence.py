"""Recover bipartite incidence from a one-leaf gate after a full labelled Artin replay."""

from collections import Counter, defaultdict
from itertools import product
from math import comb
from random import Random

from verify_calibrated_dihedral_sphere_covers import action, check, run_grouped_braid


def oriented_phases(m):
    """Rotate the two ends together, retaining the chosen first endpoint of each strip."""
    h = (m-1)//2
    a = action(m, [(2*j, 2*j+1) for j in range(h)])
    b = action(m, [(2*j+1, 2*j+2) for j in range(h)])
    cycle = [a[b[j]] for j in range(m)]
    rotation = list(range(m))
    groups = []
    for _ in range(m):
        groups.append([(rotation[2*j], rotation[2*j+1]) for j in range(h)])
        rotation = [cycle[u] for u in rotation]
    return groups


def group_cells(m, cells):
    groups = [[pair for j, pair in enumerate(phase) if (pair[0], j) in cells]
              for phase in oriented_phases(m)]
    check(sum(map(len, groups)) == len(cells), "lost a cell during phase assignment")
    return groups


def decode_cells(matrix, m, rng):
    """Read the weight-two chain and identify the two endpoints using unrelated weights."""
    nodes = sorted({u for pair in matrix for u in pair})
    names = list(range(len(nodes)))
    rng.shuffle(names)
    labels = dict(zip(nodes, names))
    neighbours = defaultdict(lambda: defaultdict(set))
    for (x, y), weight in matrix.items():
        a, b = labels[x], labels[y]
        neighbours[a][weight].add(b)
        neighbours[b][weight].add(a)
    tests = [u for u in names if not neighbours[u][2]]
    if not tests:
        return set()
    triangles = {frozenset((u, v, w))
                 for u in names for v in neighbours[u][2]
                 for w in neighbours[u][2] & neighbours[v][2]}
    check(len(triangles) == m-1, "incorrect calibration length")
    adjacent = {t: [s for s in triangles if t != s and t & s] for t in triangles}
    order = [next(t for t in triangles if len(adjacent[t]) == 1)]
    while len(order) < len(triangles):
        order.append(next(s for s in adjacent[order[-1]] if s not in order))
    edge_points = {next(iter(neighbours[x][1])) for x in tests}
    if any(t & edge_points for t in order[1::2]):
        order.reverse()
    check(all(not t & edge_points for t in order[1::2]), "inconsistent alternating path colours")
    middle = [next(iter(t & s)) for t, s in zip(order, order[1:])]
    endpoints = []
    for t, internal in ((order[0], middle[0]), (order[-1], middle[-1])):
        candidates = t - {internal}
        touched = [u for u in candidates if neighbours[u][6]]
        endpoints.append(touched[0] if touched else min(candidates - edge_points))
    ranks = {u: j for j, u in enumerate((endpoints[0], *middle, endpoints[1]))}
    cells = set()
    for x in tests:
        check(len(neighbours[x][1]) == len(neighbours[x][6]) == 1, "test incidence not unique")
        u = next(iter(neighbours[x][6]))
        p = next(iter(neighbours[x][1]))
        j = next(i for i, t in enumerate(order[::2]) if p in t)
        cells.add((ranks[u], j))
    check(len(cells) == len(tests), "two tests gave the same incidence")
    return cells


def check_fixed_targets(rng, maximum_degree=22):
    for t in (1, 2, 3):
        expected = Counter()
        observed = Counter()
        seen = set()
        # The common target has p=t+1 gates. Vary the sheet path under that same braid.
        for h in range(max(2, (t+1)//2), (maximum_degree-3-t)//4 + 1):
            m = 2*h+1
            phases = oriented_phases(m)
            base_degree = 4*h+3  # the central/Z sheets, and the distinguished X_0 leaf
            for d in range(base_degree, maximum_degree+1):
                n = d-base_degree
                # Inclusion/exclusion for [z^n]((1+z)^h-1)^t.
                expected[d] += sum((-1)**(t-k)*comb(t,k)*comb(h*k,n)
                                   for k in range(t+1))
            for masks in product(range(1, 1 << h), repeat=t):
                d = base_degree+sum(mask.bit_count() for mask in masks)
                if d > maximum_degree:
                    continue
                groups = [[phases[0][0]]]
                cells = {(phases[0][0][0], 0)}
                for i, mask in enumerate(masks, 1):
                    group = []
                    for j, pair in enumerate(phases[i]):
                        if mask & (1 << j):
                            group.append(pair)
                            cells.add((pair[0], j))
                    groups.append(group)
                matrix, crossings = run_grouped_braid(m, groups, single_arm=True)
                check(crossings == 52*(t+1)+28, "target crossing count depends on h")
                recovered = decode_cells(matrix, m, rng)
                check(recovered == cells, "fixed-target incidence recovery failed")
                signature = (m, frozenset(recovered))
                check(signature not in seen, "two inputs have the same anonymous recovery")
                seen.add(signature)
                observed[d] += 1
        check(observed == expected, "fixed-target degree distribution disagrees with its series")
        print(f"t={t}, degrees through {maximum_degree}, {sum(observed.values())} certificates")


def main():
    rng = Random(891)
    check_fixed_targets(rng)
    check_permutation_blocks(rng)
    for m in (5, 7, 11):
        h = (m-1)//2
        possible = tuple(product(range(m), range(h)))
        if m == 5:
            cases = ({cell for j, cell in enumerate(possible) if mask & (1 << j)}
                     for mask in range(1 << len(possible)))
        else:
            cases = [set(), set(possible), {cell for cell in possible if cell[0] == 0},
                     {cell for cell in possible if cell[1] == 0}]
            cases.extend({cell for cell in possible if rng.randrange(3) == 0}
                         for _ in range(32))
        count = 0
        for cells in cases:
            groups = group_cells(m, cells)
            matrix, crossings = run_grouped_braid(m, groups, single_arm=True)
            check(crossings == 52*m+28, "wrong crossing count")
            for _ in range(2):
                check(cells == decode_cells(matrix, m, rng), "failed anonymous incidence recovery")
            count += 1
        print(f"m={m}, {count} incidences, {52*m+28} braid crossings")


def check_permutation_blocks(rng):
    for k in range(1, 6):
        t = 2*k
        for block_count in (1, 2):
            for remainder in range(9*k):
                padding_strips, padding_arms = divmod(remainder, 4)
                h = t+4+2*k*block_count+padding_strips
                m = 2*h+1
                phases = oriented_phases(m)
                chosen = [{0}] + [{t} for _ in range(t)]
                chosen[1].update(range(t+1, t+1+padding_arms))
                inputs = []
                for block in range(block_count):
                    start = t+4+2*k*block
                    permutation = rng.sample(range(k), k)
                    inputs.append(permutation)
                    for x, y in enumerate(permutation):
                        strip = start+k+y
                        phase = k+y-x
                        chosen[phase].add(strip)
                arms = {(phases[i][j][0], j) for i, indices in enumerate(chosen) for j in indices}
                degree = 2*m+len(arms)
                check(degree == 5*t+19+9*k*block_count+remainder, "incorrect padded degree")
                for block, original in enumerate(inputs):
                    start = t+4+2*k*block
                    recovered = sorted((u//2-start, j-start-k) for u, j in arms
                                       if start+k <= j < start+2*k)
                    check(recovered == list(enumerate(original)), "incorrect permutation block")
    print("permutation transfers, repeated blocks and all degree residues checked through width five")


if __name__ == "__main__":
    main()
