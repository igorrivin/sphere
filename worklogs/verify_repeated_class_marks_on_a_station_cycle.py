"""Check shared class marks and the exact price of retaining the next live carriers."""

from itertools import product

from verify_independent_book_page_cuts import FaceTable
from verify_interleaved_two_hub_reset import occurrence_split
from verify_link_source_propagation import incident_edges
from verify_paired_stations_on_one_handlebody_cusp import setup


def write_classes(word, *, keep_empty=False):
    q, r, back = 0, 1, 2
    tri, refs, sites = setup(len(word))
    accumulated_cost = 0
    history = []
    current_owner = None
    for value in sorted(set(word)):
        table = FaceTable(tri, refs)
        chosen = [s for s, letter in zip(sites, word) if letter == value]
        waiting = [s for s, letter in zip(sites, word) if letter >= value]
        branches = {}
        if current_owner is not None:
            available = {table.edge_id(f, q, r): f for f in table.lookup((q, r, current_owner))}
            if keep_empty:
                active = incident_edges(tri, table, q, r)
            else:
                active = {table.edge_id(f, q, r) for s in waiting
                          for f in table.lookup((q, r, s))}
            branches = {i: available[i] for i in active}
            assert len({table.edge_id(f, q, current_owner) for f in branches.values()}) == 1

        if current_owner is not None and not keep_empty:
            runs = sum(word[i-1] < value <= letter for i, letter in enumerate(word))
            assert len(branches) == runs
        arms = [(current_owner, f) for f in branches.values()]
        for target in chosen:
            (gate,) = table.lookup((q, r, target))
            arms.append((target, gate))
        frames = [(i, f, (corners[r], corners[v], corners[q])) for v, (i, f, corners) in arms]
        fresh = len(sites) + len(history) + 3
        before = tri.size()
        refs[fresh] = occurrence_split(tri, (), refs[q], face_frames=frames)
        price = 2*(len(chosen) + len(branches))
        assert tri.size() - before == price
        accumulated_cost += price
        history.append((fresh, frozenset(chosen)))
        current_owner = fresh

        table = FaceTable(tri, refs)
        (owner_edge,) = incident_edges(tri, table, q, fresh)
        pages = table.lookup((q, r, fresh))
        assert {table.edge_id(f, q, fresh) for f in pages} == {owner_edge}
        visible = {table.edge_id(f, q, r) for f in pages}
        for s, letter in zip(sites, word):
            if letter > value:
                (gate,) = table.lookup((q, r, s))
                assert table.edge_id(gate, q, r) in visible
        for old_owner, record in history:
            assert {s for s in sites if incident_edges(tri, table, s, old_owner)} == record
    for i, (first, _) in enumerate(history):
        for j in range(i):
            other = history[j][0]
            assert bool(incident_edges(tri, table, first, other)) == (i == j+1)
    if not keep_empty:
        rank = {letter: i for i, letter in enumerate(sorted(set(word)))}
        variation = sum(abs(rank[letter] - rank[word[i-1]]) for i, letter in enumerate(word))
        assert tri.size() == 5*len(word) + variation
    (read_edge,) = incident_edges(tri, table, back, r)
    ring = [table.names[e.simplex().vertex(e.vertices()[2]).index()]
            for e in tri.edge(read_edge).embeddings()]
    assert any(list(sites) == order[i:] + order[:i]
               for order in (ring, ring[::-1]) for i in range(len(ring)))
    assert tri.size() == 3*len(word) + accumulated_cost and tri.isSphere()
    return tri.size()


if __name__ == "__main__":
    for row in product(range(3), repeat=5):
        write_classes(row)
    row = (0, 1, 2, 3, 4)*3
    sparse = write_classes(row)
    full = write_classes(row, keep_empty=True)
    print(f"{len(row)} stations and {len(set(row))} classes, {sparse} vs {full} tetrahedra")
    for width in (8, 16, 32):
        row = tuple(range(width))
        sparse = write_classes(row)
        print(f"{width} consecutive singleton classes: {sparse} tetrahedra")
    print("243 ternary words read back from the physical sphere edges and the fixed station order.")
