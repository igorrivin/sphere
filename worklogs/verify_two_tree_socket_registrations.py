"""Check the diagonal choice on two different edge-labelled trees of actual balls."""

from itertools import pairwise, product

from verify_staggered_two_lane_book import (
    R,
    add_boundary_prism,
    build_and_check,
    join,
    socket_faces,
)


def independent(columns):
    pivots = {}
    for value in columns:
        while value:
            bit = value.bit_length() - 1
            if bit not in pivots:
                pivots[bit] = value
                break
            value ^= pivots[bit]
        else:
            return False
    return True


def registration(first_order, second_order):
    size = len(first_order)

    def path_columns(order):
        columns = [0] * size
        current = 0
        for i in order:
            columns[i] = current
            current ^= 1 << i
        return columns

    base = [a ^ b for a, b in zip(path_columns(first_order), path_columns(second_order))]
    columns, bits = [], []
    for k, value in enumerate(base):
        mask = (1 << (k + 1)) - 1
        kept = [previous & mask for previous in columns]
        bit = 0 if independent([*kept, value & mask]) else 1
        columns.append(value ^ (bit << k))
        bits.append(bit)
        assert independent([entry & mask for entry in columns])
    return bits


def assemble_donor(unit, order):
    donor = R.Triangulation3(unit.tri)
    width = unit.tri.size()
    for _ in order[1:]:
        donor.insertTriangulation(unit.tri)

    def window(label, names):
        ((i, j),) = [(i, j) for i, j, key in unit.facets(boundary_only=True) if key == set(names)]
        return i + label * width, j, tuple(unit.cells[i].index(s) for s in names)

    for left, right in pairwise(order):
        add_boundary_prism(donor, window(left, "Azy"), window(right, "ACD"))
    assert donor.isValid() and donor.isBall()
    return donor


def cut_pages(tri, unit, ranks):
    width = unit.tri.size()
    for e, x in enumerate(ranks):
        for a, b in [("A", "U"), ("U", "V")]:
            i, side = next((i, j) for i, j, names in unit.facets() if names == {a, b, x})
            tri.tetrahedron(e * width + i).unjoin(side)
    components = tri.triangulateComponents()
    assert len(components) == len(ranks) + 1 and all(piece.isBall() for piece in components)


def verify():
    order_a, order_b = (0, 1, 2, 3), (1, 3, 0, 2)
    bits = registration(order_a, order_b)
    unit = build_and_check(2)
    sides = socket_faces(unit)
    size = unit.tri.size()
    full_a = assemble_donor(unit, order_a)
    full_b = assemble_donor(unit, order_b)
    mirror = {"V": "V", "U": "U", "A": "A", "z": "Q", "Q": "z", "t": "L", "L": "t"}
    tests = 0
    for ranks in product(range(2), repeat=8):
        a, b = R.Triangulation3(full_a), R.Triangulation3(full_b)
        cut_pages(a, unit, ranks[:4])
        cut_pages(b, unit, ranks[4:])
        across = a.size()
        a.insertTriangulation(b)
        for e, bit in enumerate(bits):
            for i, side, names in sides.values():
                mirrored = [mirror.get(v, "outside") for v in names] if bit else names
                other_key = frozenset(v for k, v in enumerate(mirrored) if k != side)
                j, mate, other = sides[other_key]
                join(
                    (a.tetrahedron(e * size + i), mirrored, side),
                    (a.tetrahedron(across + e * size + j), other, mate),
                )
        components = a.triangulateComponents()
        assert a.isValid() and len(components) == 2 and all(piece.isBall() for piece in components)
        tests += 1
    print(
        f"{tests} pairs of rank vectors, distinct labelled dual paths, registration {bits}, always two balls"
    )


if __name__ == "__main__":
    verify()
