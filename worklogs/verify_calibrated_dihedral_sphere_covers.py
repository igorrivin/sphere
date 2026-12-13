"""Replay the downstairs Artin braid and decode its anonymous ramification matrix."""

from collections import Counter, defaultdict
from itertools import combinations, product
from random import Random


def check(condition, message):
    if not condition:
        raise ValueError(message)


def edge(a, b):
    return (a, b) if a < b else (b, a)


def action(size, edges):
    result = list(range(size))
    for a, b in edges:
        result[a], result[b] = b, a
    return result


def conjugate(row, perm):
    return {edge(perm[a], perm[b]): point for (a, b), point in row.items()}


def reflection_pairs(m):
    a = action(m, [(i, i+1) for i in range(0, m-1, 2)])
    b = action(m, [(i, i+1) for i in range(1, m-1, 2)])
    c = [a[b[i]] for i in range(m)]
    row = {edge(i, a[i]): i for i in range(m) if i < a[i]}
    result = []
    for _ in range(m):
        result.append(tuple(sorted(row)))
        row = conjugate(row, c)
    check(len({pair for choices in result for pair in choices}) == m*(m-1)//2,
          "a central pair has no unique phase")
    return result


def grouped_branch_rows(m, groups, single_arm=False):
    # Rows are Z,B,A,X_0,... . Each simple ramification point has its own name.
    raw = [[(j, m+j) for j in range(m)],
           [(j, j+1) for j in range(1, m-1, 2)],
           [(j, j+1) for j in range(0, m-1, 2)]]
    next_leaf = 2*m
    for pairs in groups:
        arms = []
        for u, v in pairs:
            arms.append((u, next_leaf))
            next_leaf += 1
            if not single_arm:
                arms.append((v, next_leaf))
                next_leaf += 1
        raw.append(arms)
    return [{pair: (colour, j) for j, pair in enumerate(pairs)}
            for colour, pairs in enumerate(raw)]


def run_braid(m, choices):
    return run_grouped_braid(m, tuple((pair,) for pair in choices))


def run_grouped_braid(m, groups, *, single_arm=False):
    phase_count = len(groups)
    check(1 <= phase_count <= m, "expected an initial segment of the reflections")
    arms_per_test = 1 if single_arm else 2
    size = 2*m + arms_per_test*sum(map(len, groups))
    original = grouped_branch_rows(m, groups, single_arm)
    rows = original.copy()
    half_linkings = Counter()
    crossings = 0
    reflection = reflection_pairs(m)

    def crossing(i, sign):
        # Positive Hurwitz sends (g,h) to (g h g^-1,g). Both factors are involutions.
        nonlocal crossings
        left, right = rows[i:i+2]
        if sign == 1:
            rows[i:i+2] = [conjugate(right, action(size, left)), left]
        else:
            rows[i:i+2] = [right, conjugate(left, action(size, right))]
        crossings += 1

    def twists(i, turns, expected_degrees):
        left, right = rows[i:i+2]
        p, q = action(size, left), action(size, right)
        boundary = [p[q[j]] for j in range(size)]
        visited = set()
        active_degrees = []
        for start in range(size):
            if start in visited:
                continue
            orbit = set()
            j = start
            while j not in orbit:
                orbit.add(j)
                j = boundary[j]
            visited.update(orbit)
            check(all(p[j] in orbit and q[j] in orbit for j in orbit),
                  "a restricted component has multiple boundary cycles")
            marks = [pt for row in (left, right) for (u, v), pt in row.items() if u in orbit]
            check(len(marks) == len(orbit)-1, "a local sheet component is not a tree")
            if len(marks) < 2:
                if len(orbit) == 2 and turns % 2:
                    # The odd power of this degree-two boundary is its deck swap.
                    a, b = orbit
                    check(len(marks) == 1 and boundary[a] == b and boundary[b] == a,
                          "odd inactive two-sheet action was not the disk deck swap")
                continue
            active_degrees.append(len(orbit))
            numerator = 2*turns
            check(numerator % len(orbit) == 0, "unexpected fraction of a half-turn")
            for x, y in combinations(marks, 2):
                half_linkings[edge(x, y)] += numerator // len(orbit)
        check(sorted(active_degrees) == sorted(expected_degrees), "wrong rotating disks")
        for _ in range(2*turns):
            crossing(i, 1)
        check(rows[i].keys() == left.keys() and rows[i+1].keys() == right.keys(),
              "a local gate failed to preserve the sheet tuple")

    # Eight full twists around Z,A, then around Z,B (the first crosses B and returns).
    crossing(0, 1)
    twists(1, 8, [4]*((m-1)//2))
    crossing(0, -1)
    twists(0, 8, [4]*((m-1)//2))

    # Transport Z over B,A and successively over each previous X, then sweep back.
    crossing(0, 1)
    crossing(1, 1)
    for i in range(phase_count):
        twists(i+2, 18, [3]*(arms_per_test*len(groups[i])))
        if i+1 < phase_count:
            crossing(i+2, 1)
    for j in reversed(range(phase_count+1)):
        crossing(j, -1)
    check(rows == original, "the calibration changed a named ramification point")

    # At each visit move the B,A packet past the previous X. On B,A, phi is
    # NEGATIVE: (BA)^-1=AB. Initial phase zero costs no phi.
    packet_moves = []
    a = action(m, original[2])
    b = action(m, original[1])
    c_inverse = [b[a[j]] for j in range(m)]
    pullback = list(range(m))
    selected_a = {}
    for i in range(phase_count):
        if i:
            for j in (i+1, i):
                crossing(j, 1)
                packet_moves.append(j)
            for _ in range(2):
                crossing(i+1, -1)
        current_a, current_x = rows[i+2:i+4]
        check(tuple(sorted(current_a)) == reflection[i], "wrong conjugated reflection")
        check(current_x == original[3+i], "the unvisited X basing was changed")
        for j, (u, v) in enumerate(groups[i]):
            pair = edge(u, v)
            check(pair in current_a, "requested pair is absent at its phase")
            expected_point = original[2][edge(pullback[u], pullback[v])]
            check(current_a[pair] == expected_point, "the A point has the wrong ancestry")
            selected_a[i, j] = expected_point
        if single_arm:
            twists(i+2, 3, [3]*len(groups[i]))
        else:
            twists(i+2, 2, [4]*len(groups[i]))
        pullback = [c_inverse[j] for j in pullback]
    for j in reversed(packet_moves):
        crossing(j, -1)
    for _ in range(2*(phase_count-1)):
        crossing(1, 1)
    crossings_per_phase = 52 if single_arm else 50
    check(crossings == crossings_per_phase*phase_count+28, "downstairs crossing count changed")

    # Close ramification trajectories by identifying the final and initial
    # points over each named transposition. Compute link values after closure.
    component = {}
    for colour, (old, new) in enumerate(zip(original, rows)):
        check(old.keys() == new.keys(), "the entire pure braid failed to lift")
        for pair, point in old.items():
            if colour < 3 or single_arm:
                check(new[pair] == point, "a stationary point moved")
                component[point] = point
            else:
                j = point[1]
                check(new[pair] == (colour, j ^ 1), "incorrect two-point orbit in a grouped fibre")
                component[point] = (colour, j//2)
    matrix = Counter()
    for (x, y), weight in half_linkings.items():
        a, b = component[x], component[y]
        if a != b:
            matrix[edge(a, b)] += weight
    check(all(v % 2 == 0 for v in matrix.values()), "nonintegral closed linking")
    matrix = {pair: v//2 for pair, v in matrix.items()}
    expected = {}
    for row in original[1:3]:
        for (u, v), point in row.items():
            for x, y in combinations(((0, u), (0, v), point), 2):
                expected[edge(x, y)] = 2
    for i, pairs in enumerate(groups):
        for j, (u, v) in enumerate(pairs):
            x = (3+i, j)
            expected[edge(x, (0, u))] = 6
            if not single_arm:
                expected[edge(x, (0, v))] = 6
            expected[edge(x, selected_a[i, j])] = 1
    check(matrix == expected, "closed local rotations disagree with the prescribed matrix")
    return matrix, crossings


def decode(matrix, m, rng):
    grouped = decode_groups(matrix, m, rng)
    check(all(len(pairs) == 1 for pairs in grouped), "expected one variable in each phase")
    return tuple(pairs[0] for pairs in grouped)


def decode_groups(matrix, m, rng):
    named = sorted({u for pair in matrix for u in pair})
    names = list(range(len(named)))
    rng.shuffle(names)
    rename = dict(zip(named, names))
    neighbours = defaultdict(lambda: defaultdict(set))
    for (a, b), weight in matrix.items():
        u, v = rename[a], rename[b]
        neighbours[u][weight].add(v)
        neighbours[v][weight].add(u)

    triangles = {frozenset((u, v, w)) for u in names for v in neighbours[u][2]
                 for w in neighbours[u][2] & neighbours[v][2]}
    check(len(triangles) == m-1, "wrong number of calibration triangles")
    adjacent = {t: [s for s in triangles if s != t and s & t] for t in triangles}
    if all(neighbours[u][2] for u in names):
        return ((),)*m
    answers = []
    for first in [t for t in triangles if len(adjacent[t]) == 1]:
        path = [first]
        while len(path) < len(triangles):
            later = [t for t in adjacent[path[-1]] if t not in path]
            check(len(later) == 1, "weight-two triangles do not form a chain")
            path.append(later[0])
        if any(neighbours[u][1] for t in path[1::2] for u in t):
            continue  # every Y touched by a weight-one edge belongs to A
        middle = [next(iter(a & b)) for a, b in zip(path, path[1:])]
        ends = []
        for t, centre in ((path[0], middle[0]), (path[-1], middle[-1])):
            private = t - {centre}
            touched = [u for u in private if neighbours[u][6]]
            candidates = touched or [u for u in private if not neighbours[u][1]]
            check(candidates, "could not identify the terminal sheet")
            ends.append(min(candidates))  # ambiguity here can only involve unused endpoints
        core = [ends[0], *middle, ends[1]]
        core_index = {u: j for j, u in enumerate(core)}
        phase = {pair: i for i, pairs in enumerate(reflection_pairs(m)) for pair in pairs}
        decoded = defaultdict(list)
        for x in names:
            if neighbours[x][2]:
                continue
            pair = tuple(sorted(core_index[u] for u in neighbours[x][6]))
            check(len(pair) == 2 and len(neighbours[x][1]) == 1, "bad variable component")
            i = phase[pair]
            decoded[i].append(pair)
        answers.append(tuple(tuple(sorted(decoded[i])) for i in range(m)))
    check(len(answers) == 1, "weight-one edges did not determine path orientation")
    return answers[0]


def main():
    rng = Random(1729)
    counts = []
    for m in (5, 7, 9):
        pairs = reflection_pairs(m)
        if m == 5:
            cases = list(product(*pairs))
        else:
            cases = {tuple(rng.choice(row) for row in pairs) for _ in range(28)}
            cases.add(tuple(row[0] for row in pairs))
            cases.add(tuple(row[-1] for row in pairs))
        for choices in cases:
            matrix, crossings = run_braid(m, choices)
            for _ in range(3):
                check(decode(matrix, m, rng) == choices, "anonymous inverse changed a choice")
        counts.append(f"m={m}: {len(cases)} tuples, {crossings} crossings")
    print("; ".join(counts))


if __name__ == "__main__":
    main()
