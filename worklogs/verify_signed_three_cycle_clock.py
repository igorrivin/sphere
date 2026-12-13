"""Check sparse signed four-strand clock inputs and their ribbon-surface genera."""

from itertools import permutations


def require(condition, message):
    if not condition:
        raise ValueError(message)


def cycle_lengths(permutation):
    visited = bytearray(len(permutation))
    for point in range(len(permutation)):
        if visited[point]:
            continue
        length = 0
        while not visited[point]:
            visited[point] = 1
            point = permutation[point]
            length += 1
        yield length


def cycle_count(permutation):
    return sum(1 for _ in cycle_lengths(permutation))


def ribbon_faces(bank_permutation):
    size = len(bank_permutation)
    edge_partner = [0] * (2 * size)
    for source, target in enumerate(bank_permutation):
        left, right = 2 * source, 2 * target + 1
        edge_partner[left], edge_partner[right] = right, left
    return cycle_count([(mate + 1) % (2 * size) for mate in edge_partner])


def progression_free(elements, modulus):
    return all((2 * middle - end) % modulus not in elements
               for middle in elements for end in elements if middle != end)


def check_two_boundary_family(sigma, clock, jumps):
    size = len(sigma)
    stations = [31 * (31 * i + role) for i in range(size) for role in (0, 1, 5)]
    inverse = [0] * size
    for i, j in enumerate(sigma):
        inverse[j] = i
    theta = []
    for i in range(size):
        theta.extend((3 * sigma[i] + 1, 3 * ((i + 1) % size) + 2, 3 * inverse[i]))
    require(cycle_count(theta) == 1 and ribbon_faces(theta) == 2, "two boundary cycles")
    turn = [(j + 1) % len(theta) for j in theta]
    for i, j in enumerate(sigma):
        y, z, x = 3 * j + 2, 3 * i, 3 * i + 1
        require(theta[y] == z and theta[z] == 3 * j + 1, "first rim triple")
        require(turn[z] == y and turn[y] == x, "second rim triple")
        require(theta[theta[theta[x]]] == 3 * ((i + 1) % size) + 1, "first rim order")
        require(turn[turn[turn[x]]] == 3 * ((i + 2) % size) + 1, "second rim order")
    outside = list(range(clock))
    for h, j in enumerate(theta):
        a, b, c = stations[h], stations[j] + 7, stations[h] + 2
        outside[a], outside[b], outside[c] = b, c, a
        require(all((y - x) % clock in jumps for x, y in ((a, b), (b, c), (c, a))),
                "role edge outside difference graph")
    full_turn = [(y + 1) % clock for y in outside]
    require(sorted(cycle_lengths(full_turn)) ==
            sorted([2] * (3 * size) + [15 * size, clock - 21 * size]),
            "fixed full turn profile")


def run(size, differences):
    require(progression_free(differences, size), "small progression")
    clock = 31 * (4 * size + 3)
    jumps = {0, -2}
    for delta in range(1 - size, size):
        if delta % size in differences:
            jumps.update((31 * delta + 7, -31 * delta - 5))
    jumps = {delta % clock for delta in jumps}
    require(progression_free(jumps, clock), "clock progression")
    inverse_two = pow(2, -1, clock)
    role_clock = 31 * (128 * size + 31)
    role_differences = {35, 35 - 31 * size}
    for delta in range(1 - size, size):
        if delta % size in differences:
            role_differences.update((31 * delta + 1, -31 * delta - 5))
    role_jumps = {0, -2}
    for delta in role_differences:
        role_jumps.update((31 * delta + 7, -31 * delta - 5))
    role_jumps = {jump % role_clock for jump in role_jumps}
    require(progression_free(role_jumps, role_clock), "role clock progression")
    count = 0
    genus_counts = {}
    for sigma in permutations(range(size)):
        if any((j - i) % size not in differences for i, j in enumerate(sigma)):
            continue
        count += 1
        check_two_boundary_family(sigma, role_clock, role_jumps)
        outside = list(range(clock))
        first, second = {}, {}
        for i, j in enumerate(sigma):
            a, b, c = 31 * i, 31 * j + 7, 31 * i + 2
            outside[a], outside[b], outside[c] = b, c, a
            start = inverse_two * (a + b) % clock
            end = inverse_two * (b + c) % clock
            require(start % 31 == 19 and end == start + 1, "sign or chronology")
            first.setdefault(start, set()).add(i)
            second.setdefault(end, set()).add(i)
            # The short C->A band and the baseline inside it exhaust this interval.
            require(list(range(2 * a + 1, 2 * c + 1)) ==
                    [2 * a + 1, 2 * (a + 1), 2 * (a + 1) + 1, 2 * c],
                    "short-side feet")
        require({phase + 1: indices for phase, indices in first.items()} == second,
                "inconsistent signed batches")
        require(cycle_count(outside) == clock - 2 * size, "outside cycle profile")
        require(all((y - x) % clock in jumps for x, y in enumerate(outside)),
                "edge outside difference graph")
        full_faces = ribbon_faces(outside)
        compressed_faces = ribbon_faces(sigma)
        genus_twice = 1 + clock - full_faces
        formula = 1 + size - cycle_count(sigma) - cycle_count(
            [(entry + 1) % size for entry in sigma])
        require(genus_twice == formula == 1 + size - compressed_faces,
                "incorrect compressed genus")
        genus = genus_twice // 2
        genus_counts[genus] = genus_counts.get(genus, 0) + 1
    print(f"k={size}, matchings={count}, genera={genus_counts}, "
          f"two-boundary genus={(3 * size - 1) // 2}")


if __name__ == "__main__":
    run(3, {0, 1})
    run(5, {0, 1})
    run(7, {0, 1, 3})
    run(9, {0, 1, 3, 4})
