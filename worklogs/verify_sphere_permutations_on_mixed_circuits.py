"""Verify the 16-flag chain's joint switch set and the exact sphere criterion."""

from itertools import combinations, permutations

from verify_three_fifths_row_seed_and_symmetric_spheres import (
    build_two_orientation_s3_chain_gm,
    components,
    zero_dipole_mirror_weld,
)


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def designated_chain(m):
    table, shores, old_flag = build_two_orientation_s3_chain_gm(m)
    selected = [old_flag[8]]
    for block in range(m):
        offset = 100 * block
        selected.extend([old_flag[offset + 2], old_flag[offset + 13]])
        if block:
            selected.append(old_flag[offset + 17])
    check(len(set(selected)) == 3 * m, "Incorrect designated edge count")
    check(all(shores[v] == 0 for v in selected), "Wrong shore")
    return table, shores, selected, old_flag[8]


def joint_circuits(table, selected, moving, separate, mixed):
    labels, _ = components(table, (moving, separate))
    check(len({labels[v] for v in selected}) == len(selected), "Short circuits coincide")
    chosen = set(selected)
    orders = []
    for colour in mixed:
        node = selected[0]
        order = []
        while True:
            if node in chosen:
                order.append(node)
            node = table[table[node][moving]][colour]
            if node == selected[0]:
                break
        check(len(order) == len(chosen), "Selected ends lie on different mixed circuits")
        orders.append(order)
    check(orders[0] == orders[1], "Mixed orders disagree")


def shuffled_table(table, selected, order):
    result = {v: row.copy() for v, row in table.items()}
    for i, j in enumerate(order):
        black, white = selected[i], table[selected[j]][0]
        result[black][0] = white
        result[white][0] = black
    return result


def transposition_length(order):
    unseen = set(range(len(order)))
    cycles = 0
    while unseen:
        cycles += 1
        node = next(iter(unseen))
        while node in unseen:
            unseen.remove(node)
            node = order[node]
    return len(order) - cycles


def sphere_links(table):
    colours = range(4)
    pair_labels = {pair: components(table, pair)[0] for pair in combinations(colours, 2)}
    for triple in combinations(colours, 3):
        _, parts = components(table, triple)
        for part in parts:
            vertices = sum(
                len({pair_labels[pair][v] for v in part})
                for pair in combinations(triple, 2)
            )
            # The component has one surface triangle per flag and three edges per two flags.
            if 2 * vertices - len(part) != 4:
                return False
    return True


def split_counts(table):
    return [len(components(table, (0, c))[1]) for c in (2, 3)]


if __name__ == "__main__":
    for m in range(1, 21):
        table, shores, selected, port = designated_chain(m)
        joint_circuits(table, selected, 0, 1, (2, 3))
        _, _, old_flag = build_two_orientation_s3_chain_gm(m)
        dual = [old_flag[8], old_flag[11], old_flag[4]]
        for block in range(1, m):
            dual.extend(old_flag[100 * block + local] for local in (17, 11, 4))
        joint_circuits(table, dual, 2, 3, (0, 1))
        mirror, mirror_shores, _, remap = zero_dipole_mirror_weld(table, shores, port)
        seam_black = mirror[remap[table[port][0]]][0]
        mirror_selected = [seam_black] + [remap[a] for a in selected if a != port]
        mirror_selected.extend(
            remap[len(table) + table[a][2]] for a in dual if a != port
        )
        check(len(set(mirror_selected)) == 6 * m - 1, "Incorrect combined mirror set")
        check(all(mirror_shores[v] == 0 for v in mirror_selected), "Mirror shore mismatch")
        joint_circuits(mirror, mirror_selected, 0, 1, (2, 3))

    table, _, selected, _ = designated_chain(2)
    before = split_counts(table)
    passed = 0
    tested = 0
    for order in permutations(range(len(selected))):
        result = shuffled_table(table, selected, order)
        t = transposition_length(order)
        split = all(a - b == t for a, b in zip(split_counts(result), before))
        check(split == sphere_links(result), f"Link discrepancy for {order}")
        passed += split
        tested += 1
    check(passed == 132, "Expected Catalan(6) spheres")
    print(f"20 chains and mirror welds; {passed} of {tested} six-position permutations give spheres")
