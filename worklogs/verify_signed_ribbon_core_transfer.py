"""Check signed ribbon faces, dual-tree cores, and the two-bank breakpoint bounds."""

from itertools import permutations


class Components:
    def __init__(self, size):
        self.parent = list(range(size))

    def find(self, item):
        while self.parent[item] != item:
            self.parent[item] = self.parent[self.parent[item]]
            item = self.parent[item]
        return item

    def join(self, left, right):
        left, right = self.find(left), self.find(right)
        if left == right:
            return False
        self.parent[right] = left
        return True


def matchings(sites):
    if not sites:
        yield ()
        return
    first, *rest = sites
    for index, other in enumerate(rest):
        for tail in matchings(rest[:index] + rest[index + 1 :]):
            yield ((first, other),) + tail


def interlacement(chords):
    return [
        sum(1 << j for j, (c, d) in enumerate(chords) if (a < c < b) != (a < d < b))
        for a, b in chords
    ]


def signed_rank(intersections, twists):
    pivots = {}
    for i, row in enumerate(intersections):
        if twists & (1 << i):
            row ^= 1 << i
        while row:
            pivot = row.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
    return len(pivots)


def faces_and_sides(chords, twists):
    size = 2 * len(chords)
    if not size:
        return 1, []
    corners = Components(2 * size)
    for site in range(size):
        corners.join(2 * site + 1, 2 * ((site + 1) % size))
    for i, (a, b) in enumerate(chords):
        twisted = bool(twists & (1 << i))
        corners.join(2 * a, 2 * b + int(not twisted))
        corners.join(2 * a + 1, 2 * b + int(twisted))
    faces = sorted({corners.find(i) for i in range(2 * size)})
    ids = {root: i for i, root in enumerate(faces)}
    sides = [(ids[corners.find(2 * a)], ids[corners.find(2 * a + 1)]) for a, _ in chords]
    return len(faces), sides


def check_core(chords, twists, rank):
    total_faces, dual_edges = faces_and_sides(chords, twists)
    assert total_faces + rank == 1 + len(chords)
    dual_tree = Components(total_faces)
    kept = [i for i, (a, b) in enumerate(dual_edges) if not dual_tree.join(a, b)]
    assert len(kept) == rank
    sites = sorted(endpoint for i in kept for endpoint in chords[i])
    ids = {endpoint: i for i, endpoint in enumerate(sites)}
    core = [(ids[chords[i][0]], ids[chords[i][1]]) for i in kept]
    core_twists = sum(((twists >> i) & 1) << j for j, i in enumerate(kept))
    assert faces_and_sides(core, core_twists)[0] == 1


def gaps(order):
    return {tuple(sorted((a, b))) for a, b in zip(order, order[1:] + order[:1])}


if __name__ == "__main__":
    signed_cases = 0
    for size in range(6):
        for chords in matchings(list(range(2 * size))):
            matrix = interlacement(chords)
            for twists in range(1 << size):
                check_core(chords, twists, signed_rank(matrix, twists))
                signed_cases += 1
    permutation_cases = 0
    for size in range(2, 8):
        source_gaps = gaps(list(range(size + 1)))
        for pi in permutations(range(size)):
            # pi gives the target position of each consecutive source chord.
            chords = [(i, size + pi[i]) for i in range(size)]
            target = [0] + [i + 1 for i in sorted(range(size), key=pi.__getitem__)]
            missing = len(source_gaps - gaps(target))
            matrix = interlacement(chords)
            minimum = min(signed_rank(matrix, twists) for twists in range(1 << size))
            assert missing <= 2 * minimum and minimum <= missing + 1
            permutation_cases += 1
    print(f"{signed_cases} signed chord charts and {permutation_cases} two-bank permutations passed")
