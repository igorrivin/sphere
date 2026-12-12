"""Two implementations of repeated group labels in genuine sphere triangulations."""

from verify_crossed_source_lunes import epoch
from verify_crossed_source_polygon_fill import source_path_fill
from verify_filtered_lookup_run_repairs import cyclic_equal, rings, seed
from verify_independent_book_page_cuts import FaceTable
from verify_link_source_propagation import incident_edges
from verify_single_active_guard_harvests import subdivide_edge
from verify_spent_paths_direct_crossed_lunes import (
    cap_fan,
    cap_square,
    crossed,
    material_loops,
    spent_path,
)


def literal_landmarks(word):
    count = len(word)
    tri, refs, sites = seed(12 * count + 3)
    active, far = 1, 3
    groups = {j: sites[9 * count + 3 * j : 9 * count + 3 * j + 3] for j in set(word)}
    receipts = []
    for i, group in enumerate(word):
        tri, refs, active, far = epoch(
            tri,
            refs,
            sites,
            active,
            far,
            i,
            group,
            receipts,
            polygonal_repair=source_path_fill,
            renewable=groups,
        )
    assert tri.isSphere()
    print(
        f"{len(word)} writes to {len(groups)} fixed true landmarks in {tri.size()} tetrahedra"
    )


def ordered_groups(word, alphabet):
    assert set(word) <= set(range(alphabet))
    n = len(word)
    tri, refs, sites = seed(n + 2 * alphabet + 2)
    q, g, w, x = range(4)
    rim = list(sites)
    doors = list(sites[n : n + 2 * alphabet : 2])
    bounds = list(sites[n + 1 : n + 2 * alphabet : 2])
    previous = bounds.copy()
    spent = set()
    pairs = []
    for i, symbol in enumerate(word):
        a = sites[i]
        start = doors[symbol]
        b = 1200000 + i
        (edge,) = incident_edges(tri, FaceTable(tri, refs), start, previous[symbol])
        assert tri.edge(edge).degree() == 4
        before = tri.size()
        tri, refs = subdivide_edge(tri, refs, start, previous[symbol], b)
        previous[symbol] = b
        rim.insert(rim.index(start) + 1, b)
        table = FaceTable(tri, refs)
        path, tips = spent_path(table, q, g, a, b, spent)
        if tips:
            tri = crossed(tri, refs, q, g, a, b)
            fresh = 4000000 + i
            cap_fan(tri, refs, q, tips, path, fresh)
            loop = (q, fresh, q, a)
            (faces, *_) = material_loops(FaceTable(tri, refs), g, loop)
            cap_square(tri, refs, g, loop, faces)
            spent.add(fresh)
        else:
            f, h = path
            assert tri.move02(*table.site(f, q, g), *table.site(h, q, g))
        spent.update((a, b))
        pairs.append((a, b))
        assert tri.size() == before + 4 + (6 + 2 * len(tips) if tips else 2)
        assert tri.isSphere()
        for poles in ((q, x), (w, g), (w, x)):
            (actual,) = rings(tri, refs, *poles)
            assert cyclic_equal(rim, actual)
        table = FaceTable(tri, refs)
        for source, tip in pairs:
            assert incident_edges(tri, table, source, tip)
        for group, door in enumerate(doors):
            between = rim[rim.index(door) + 1 : rim.index(bounds[group])]
            assert (
                between
                == [tip for k, (_, tip) in enumerate(pairs) if word[k] == group][::-1]
            )
    print(
        f"{n} source labels in {alphabet} delimited groups in {tri.size()} tetrahedra"
    )


if __name__ == "__main__":
    literal_landmarks((0, 1, 0, 1, 0, 1))
    ordered_groups((0, 1, 2, 0, 2, 1, 1, 0), 3)
