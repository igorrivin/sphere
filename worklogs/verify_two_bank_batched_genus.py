"""Compare the raw-lune surface genus, the dipole rotation and the genus-one count."""

from itertools import permutations, product
from math import comb

from verify_filtered_lookup_run_repairs import seed
from verify_independent_book_page_cuts import FaceTable
from verify_spent_paths_direct_crossed_lunes import crossed


def dipole_genus(order):
    """The identity source bank is followed by the target bank in numerical order."""
    n = len(order) + 1
    inverse_order = [0] * n
    for source, target in enumerate(order, start=1):
        inverse_order[target + 1] = source
    successor = dict(zip(inverse_order, inverse_order[1:] + inverse_order[:1]))
    product = [(successor[i] + 1) % n for i in range(n)]
    cycles, moved, unseen = 0, sum(i != j for i, j in enumerate(product)), set(range(n))
    while unseen:
        v = next(iter(unseen))
        while v in unseen:
            unseen.remove(v)
            v = product[v]
        cycles += 1
    assert (n - cycles) % 2 == 0
    genus = (n - cycles) // 2
    assert moved <= 4 * genus
    return genus, cycles


def native_genus(order):
    size = len(order)
    tri, refs, sites = seed(2 * size)
    q, g = 0, 1
    for i, target in enumerate(order):
        a, b = sites[i], sites[size + target]
        table = FaceTable(tri, refs)
        (aa,) = table.lookup((q, g, a))
        (bb,) = table.lookup((q, g, b))
        if table.edge_id(aa, q, g) == table.edge_id(bb, q, g):
            assert tri.move02(*table.site(aa, q, g), *table.site(bb, q, g))
        else:
            tri = crossed(tri, refs, q, g, a, b)
    assert tri.isValid() and tri.isOrientable()
    table = FaceTable(tri, refs)
    vertex = {role: tri.vertex(i) for i, role in table.names.items()}
    assert vertex[q].linkEulerChar() == vertex[g].linkEulerChar()
    genus = (2 - vertex[q].linkEulerChar()) // 2
    axes = sum(
        {table.names[e.vertex(i).index()] for i in range(2)} == {q, g}
        for e in tri.edges()
    )
    assert genus == 0 and tri.isSphere() or genus == 1 and tri.isTxI() or genus > 1
    assert tri.homology().rank() == 2 * genus
    return genus, axes


def rows(order):
    return [
        sum(1 << j for j, other in enumerate(order) if (j - i) * (other - value) > 0)
        for i, value in enumerate(order)
    ]


def rank(matrix):
    basis = {}
    for vector in matrix:
        while vector:
            leading = vector.bit_length() - 1
            if leading not in basis:
                basis[leading] = vector
                break
            vector ^= basis[leading]
    return len(basis)


def inflate(master, blocks):
    starts, offset = {}, 0
    for j in sorted(range(len(master)), key=master.__getitem__):
        starts[j] = offset
        offset += len(blocks[j])
    return tuple(starts[j] + value for j, block in enumerate(blocks) for value in block)


def check_blocks():
    local = [tuple(p) for n in (1, 2, 3) for p in permutations(range(n))]
    checks = 0
    for k in (2, 3):
        for master in permutations(range(k)):
            for blocks in product(local, repeat=k):
                local_ranks = [rank(rows(block)) for block in blocks]
                exposed = [
                    j
                    for j, block in enumerate(blocks)
                    if rank([*rows(block), (1 << len(block)) - 1]) > local_ranks[j]
                ]
                induced = [master[j] for j in exposed]
                combined = inflate(master, blocks)
                total = sum(local_ranks) + rank(rows(induced))
                assert total == 2 * dipole_genus(combined)[0]
                checks += 1
    print(f"{checks} block substitution identities")


def run():
    check_blocks()
    for size in range(2, 9):
        count = 0
        for order in permutations(range(size)):
            genus, faces = dipole_genus(order)
            assert faces == size + 1 - 2 * genus
            if size <= 5:
                assert native_genus(order) == (genus, faces)
            count += genus == 1
        assert count == comb(size + 2, 4)
        print(f"{size} pairs: {count} genus-one orders")


if __name__ == "__main__":
    run()
