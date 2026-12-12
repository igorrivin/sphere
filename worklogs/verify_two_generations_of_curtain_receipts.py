"""Trace a second curtain receipt from the old near flag and reverse two unequal splices."""

from dataclasses import dataclass
from itertools import combinations, pairwise

from verify_renewable_outer_pole_disk import labels_in, mate, rename, shift
from verify_staggered_two_lane_book import NamedBall, R, join
from verify_two_ended_socket_curtain import face, make_banks


def facet(i, cell, lab):
    j = next(j for j, v in enumerate(cell) if v not in lab)
    return i, j, cell


def at(tri, f):
    i, j, names = f
    return tri.tetrahedron(i), names, j


def layer(tri, cell, faces):
    tet = tri.newTetrahedron()
    for f in faces:
        i, j, _ = f
        assert tri.tetrahedron(i).adjacentTetrahedron(j) is None
        join(at(tri, f), at(tri, facet(tet.index(), cell, labels_in(f))))
    return tet.index()


def across(tri, fr, incoming, missing):
    """Follow the named face and name its opposite corner in the next cell."""
    i, _, cell = fr
    f = facet(i, cell, set(incoming))
    k, j, labels = mate(tri, f)
    other = list(labels)
    other[j] = missing
    return k, j, tuple(other)


def read_rank_bank(tri, normal, rank):
    """From ACTw, read the cut's three old faces in order without a rail index."""
    i, _, names = normal
    first = facet(i, names, set("ACT"))
    second = facet(i, names, {"A", "C", rank})
    lane = across(tri, normal, {"A", "C", rank}, "neighbour")
    last = across(tri, lane, {"C", rank, "neighbour"}, "V")
    third = facet(last[0], last[2], {"C", "V", rank})
    return [mate(tri, first), mate(tri, second), third]


@dataclass
class Prepared:
    tri: object
    signature: str
    base: int
    root: tuple
    root_terminal: list
    leaf_normal: tuple
    leaf_vface: tuple
    original_receiver: object
    original_offset: int


def prepare(n, r):
    tri, strip, receiver, offset, _, _, _ = make_banks(n, 4)
    before = tri.isoSig()
    base = tri.size()
    root = shift(face(receiver, "ATz", True), offset)
    # Restore a standard W_z near end in two tetrahedra.
    near = ("T", "C", "V", "x")
    shell = layer(
        tri,
        near,
        [shift(face(receiver, k, True), offset) for k in ("VTx", "CTx")]
        + [face(strip, "CVx", True)],
    )
    cap = ("V", "T", "C", "z")
    layer(
        tri,
        cap,
        [facet(shell, near, set("VTC")), shift(face(receiver, "VTz", True), offset)],
    )
    # Cut the OLD register through its ACT by a new unknown ordinary rank.
    cut_faces = [shift(face(receiver, "ACT"), offset)] + [
        face(strip, (o, "C", r)) for o in ("A", "V")
    ]
    sides = [[f, mate(tri, f)] for f in cut_faces]
    for i, j, _ in cut_faces:
        tri.tetrahedron(i).unjoin(j)
    assert tri.isValid() and tri.countComponents() == 2
    left = tri.tetrahedron(offset).component().index()
    right = tri.tetrahedron(offset + 1).component().index()
    assert right != left
    norm = ("A", "C", "T", r)
    normalized = {}
    for comp in (left, right):
        faces = [
            next(f for f in group if tri.tetrahedron(f[0]).component().index() == comp)
            for group in sides
        ]
        normalized[comp] = layer(tri, norm, faces[:2])
    # The second receiver uses AT as the common diagonal. Name the selected
    # station symbolically in its flags; no index is needed by the reverse walk.
    sx = "w"
    p = n - 1
    flag = lambda row: rename(row, {r: sx, p: "p"})
    new_receiver = NamedBall([("A", "T", "z", "J"), ("A", "T", "J", sx)])
    new_receiver.layer(("A", "z", "J", "p"), [("A", "z", "J")])
    new_receiver.layer(("z", "J", "p", "V"), [("z", "J", "p")])
    second_offset = tri.size()
    tri.insertTriangulation(new_receiver.tri)
    terms = [root, flag(facet(normalized[left], norm, {"A", "T", r}))]
    terms.extend(flag(face(strip, (o, p, "z"), True)) for o in ("A", "V"))
    for f in terms:
        g = shift(face(new_receiver, labels_in(f), True), second_offset)
        join(at(tri, f), at(tri, g))
    assert (
        tri.isValid()
        and tri.countComponents() == 2
        and all(c.isBall() for c in tri.triangulateComponents())
    )
    # Extra left-bank cuts really are proper after the second receipt.
    for fresh in range(r + 1, p):
        refs = [
            shift(face(new_receiver, "ATJ"), second_offset),
            shift(face(receiver, "ACT"), offset),
        ]
        refs.extend(face(strip, (o, "C", fresh)) for o in ("A", "V"))
        trial = R.Triangulation3(tri)
        edges = {}
        for i, j, _ in refs:
            tet = trial.tetrahedron(i)
            for a, b in combinations([c for c in range(4) if c != j], 2):
                e = tet.edge(a, b).index()
                edges[e] = edges.get(e, 0) + 1
        assert sorted(edges.values()) == [1] * 6 + [2] * 3
        assert all(
            trial.edge(e).isBoundary() == (count == 1) for e, count in edges.items()
        )
        for i, j, _ in refs:
            trial.tetrahedron(i).unjoin(j)
        assert (
            trial.isValid()
            and trial.countComponents() == 3
            and all(c.isBall() for c in trial.triangulateComponents())
        )
    leaf_pages = []
    for keys in [{"A", "J", sx}, {"J", "T", sx}]:
        leaf_pages.append(shift(face(new_receiver, keys, True), second_offset))
    leaf_pages.append(flag(facet(normalized[left], norm, {"T", "C", r})))
    leaf_pages.append(
        flag(
            next(
                f
                for f in sides[-1]
                if tri.tetrahedron(f[0]).component().index() == left
            )
        )
    )
    outside = flag(
        next(f for f in sides[-1] if tri.tetrahedron(f[0]).component().index() == right)
    )
    return Prepared(
        tri,
        before,
        base,
        root,
        leaf_pages,
        flag((normalized[right], 0, norm)),
        outside,
        receiver,
        offset,
    )


def check(n, r):
    data = prepare(n, r)
    tri, before, root, base = data.tri, data.signature, data.root, data.base
    leaf_pages, receiver, offset = (
        data.root_terminal,
        data.original_receiver,
        data.original_offset,
    )
    sx = "w"
    # Attach a foreign bank at the four-face terminal W'_w.
    rest = NamedBall(
        [
            (a, b, x, y)
            for a, b in pairwise(("A", "J", "T", "C", "V"))
            for x, y in pairwise((sx, "q", "u"))
        ]
    )
    foreign_offset = tri.size()
    tri.insertTriangulation(rest.tri)
    for f in leaf_pages:
        join(at(tri, f), at(tri, shift(face(rest, labels_in(f), True), foreign_offset)))
    assert (
        tri.isValid()
        and tri.countComponents() == 2
        and all(c.isBall() for c in tri.triangulateComponents())
    )
    # INVERSE. The sole near flag is the old ATz in the first receiver.
    second_near = across(tri, root, "ATz", "J")
    second_far = across(tri, second_near, "ATJ", sx)
    current = across(tri, second_far, {"A", "T", sx}, "C")
    prefix = across(tri, current, {"A", "C", sx}, "neighbour")
    vbank = across(tri, prefix, {"C", sx, "neighbour"}, "V")
    found = [
        facet(second_far[0], second_far[2], keys)
        for keys in [{"A", "J", sx}, {"J", "T", sx}]
    ]
    found.extend(
        [
            facet(current[0], current[2], {"T", "C", sx}),
            facet(vbank[0], vbank[2], {"V", "C", sx}),
        ]
    )
    assert {(i, j) for i, j, _ in found} == {(i, j) for i, j, _ in leaf_pages}
    for i, j, _ in found:
        tri.tetrahedron(i).unjoin(j)
    assert tri.countComponents() == 3 and all(
        c.isBall() for c in tri.triangulateComponents()
    )
    # The first receiver itself had been split. Its far flagged tile abuts the
    # other normalized rank cap across ACT, so both old cuts now have a name.
    other_core = (offset + 1, 0, receiver.cells[1])
    other = across(tri, other_core, "ACT", sx)
    restorations = [read_rank_bank(tri, cell, sx) for cell in (current, other)]
    # Only bounded tagged caps/receiver cells are deleted after detaching the
    # foreign component above. The trial fixture keeps that component at tail.
    while tri.size() > base:
        tri.removeTetrahedronAt(tri.size() - 1)
    for f, g in zip(*restorations, strict=True):
        join(at(tri, f), at(tri, g))
    assert tri.isBall() and tri.isoSig() == before
    first_far = across(tri, (offset, 0, receiver.cells[0]), "ACT", "s")
    old_seam = [facet(first_far[0], first_far[2], set(key)) for key in ("ATs", "TCs")]
    old_norm = across(tri, first_far, "ACs", "neighbour")
    old_vbank = across(tri, old_norm, {"C", "s", "neighbour"}, "V")
    old_seam.append(facet(old_vbank[0], old_vbank[2], set("VCs")))
    for i, j, _ in old_seam:
        tri.tetrahedron(i).unjoin(j)
    assert (
        tri.isValid()
        and tri.countComponents() == 2
        and all(c.isBall() for c in tri.triangulateComponents())
    )
    return 1


def paired_inverse(widths, ranks):
    sources = [prepare(n, r) for n, r in zip(widths, ranks, strict=True)]
    cut = R.Triangulation3(sources[0].tri)
    shifts = (0, cut.size())
    cut.insertTriangulation(sources[1].tri)
    ends = []
    for side, data in enumerate(sources):
        near = shift(data.leaf_normal, shifts[side])
        cap = ("A", "T", "J", "w")
        k = layer(cut, cap, [facet(near[0], near[2], set("ATw"))])
        leaf = [facet(k, cap, set(key)) for key in ("AJw", "JTw")]
        leaf.extend(
            [facet(near[0], near[2], set("TCw")), shift(data.leaf_vface, shifts[side])]
        )
        ends.append({labels_in(f): f for f in leaf})
    for side, data in enumerate(sources):
        for f in data.root_terminal:
            g = ends[1 - side][labels_in(f)]
            join(at(cut, shift(f, shifts[side])), at(cut, g))
    assert (
        cut.isValid()
        and cut.countComponents() == 2
        and all(c.isBall() for c in cut.triangulateComponents())
    )
    # Both opposite-shore caps are read across the latest physical seams.
    # Only the old near flags enter this reverse traversal.
    pairs = [{}, {}]
    seams = []
    for side, data in enumerate(sources):
        root = shift(data.root, shifts[side])
        nearest = across(cut, root, "ATz", "J")
        far = across(cut, nearest, "ATJ", "w")
        current = across(cut, far, "ATw", "C")
        prefix = across(cut, current, "ACw", "n")
        vb = across(cut, prefix, {"C", "w", "n"}, "V")
        recorded = [facet(far[0], far[2], set(key)) for key in ("AJw", "JTw")]
        recorded.extend(
            [facet(current[0], current[2], set("TCw")), facet(vb[0], vb[2], set("CVw"))]
        )
        adapter = across(cut, far, "AJw", "T")
        borrowed = across(cut, adapter, "ATw", "C")
        pairs[side]["root"] = read_rank_bank(cut, current, "w")
        pairs[1 - side]["leaf"] = read_rank_bank(cut, borrowed, "w")
        seams.extend(recorded)
    for i, j, _ in seams:
        cut.tetrahedron(i).unjoin(j)
    assert cut.countComponents() == 4 and all(
        c.isBall() for c in cut.triangulateComponents()
    )
    # The four newly exposed components retain both unchanged source cores.
    keep = [
        i + start
        for data, start in zip(sources, shifts, strict=True)
        for i in range(data.base)
    ]
    indices = {old: new for new, old in enumerate(keep)}
    for i in reversed(range(cut.size())):
        if i not in indices:
            cut.removeTetrahedronAt(i)
    for pair in pairs:
        for (i, j, left), (k, l, right) in zip(pair["root"], pair["leaf"], strict=True):
            join(
                (cut.tetrahedron(indices[i]), left, j),
                (cut.tetrahedron(indices[k]), right, l),
            )
    assert cut.isValid() and sorted(
        c.isoSig() for c in cut.triangulateComponents()
    ) == sorted(d.signature for d in sources)
    return 1


if __name__ == "__main__":
    print(
        f"{sum(check(n, r) for n in (5, 9, 13) for r in range(n - 2))} two-register inverses from bounded native flags"
    )

    print(
        f"{sum(paired_inverse((n, n + 2), (r, n - r - 1)) for n in (5, 8) for r in range(n - 2))} reciprocal inverses using only the two near flags"
    )
