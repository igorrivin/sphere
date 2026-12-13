"""Recover the old polygon and the word from private edges joining annulus banks."""

from argparse import ArgumentParser
from collections import defaultdict

from verify_padded_crossing_receiver_pairs import insert_pillow
from verify_single_rail_path_writes import other, pillow_wings
from verify_socket_hopf_band import R, fold
from verify_unordered_cone_decoder import compose, facet_table, inverse


def bank_pillow(tri, tips, u, g):
    """Join the two private tips on their common folded inner rim edge UG."""
    by_edge = defaultdict(dict)
    for edge in tri.edges():
        if {edge.vertex(i).index() for i in (0, 1)} != {u, g}:
            continue
        for emb in edge.embeddings():
            tet, p = emb.simplex(), emb.vertices()
            tip = tet.vertex(p[2]).index()
            if tip in tips:
                by_edge[edge.index()][tip] = tet.index(), p[3], tuple(p[j] for j in range(3))
    flags, = [row for row in by_edge.values() if len(row) == 2]
    return insert_pillow(tri, *(flags[t] for t in tips))


def mark_pillow(tri, first, edge_roles, paired, pillow_marks):
    """Store ordered local corners and one type bit on each new tetrahedron."""
    for cell in (first, first + 1):
        tet = tri.tetrahedron(cell)
        corners = tuple(next(k for k in range(4) if tet.vertex(k).index() == v) for v in edge_roles)
        pillow_marks[cell] = corners, paired


def restore(tri, cone_marks, pillow_marks):
    """Heal every altered old pairing. No job index or processing order is supplied."""
    table = facet_table(tri)
    through = {}

    def pair(a, face, b, perm):
        target = perm[face]
        assert (a, face) not in through and (b, target) not in through
        through[a, face] = b, perm
        through[b, target] = a, inverse(perm)

    pillow_groups = defaultdict(list)
    for cell, (roles, paired) in pillow_marks.items():
        edge = tri.tetrahedron(cell).edge(roles[2], roles[3]).index()
        pillow_groups[edge].append((cell, roles, paired))
    bank_edges = []
    for edge, group in pillow_groups.items():
        (a, ar, paired), (b, br, also_paired) = group
        assert paired == also_paired
        perm = tuple(br[ar.index(j)] for j in range(4))
        for f in ar[2:]:
            pair(a, f, b, perm)
        if paired:
            bank_edges.append(tuple(tri.edge(edge).vertex(j).index() for j in (0, 1)))

    old_bases = defaultdict(dict)
    for cell, tile in cone_marks.items():
        if tile is not None:
            apex = tri.tetrahedron(cell).vertex(3).index()
            assert tile not in old_bases[apex]
            old_bases[apex][tile] = cell
    assert len({a for ends in bank_edges for a in ends}) == 2 * len(bank_edges) == len(old_bases)
    for left, right in bank_edges:
        bases = old_bases[left]
        assert bases.keys() == old_bases[right].keys()
        for tile, cell in bases.items():
            pair(cell, 3, old_bases[right][tile], (0, 1, 2, 3))

    old = set(range(tri.size())) - set(cone_marks) - set(pillow_marks)
    index = {cell: new for new, cell in enumerate(sorted(old))}
    repaired = R.Triangulation3()
    repaired.newTetrahedra(len(old))
    for cell in old:
        for f in range(4):
            end, transport = table[cell, f]
            seen = set()
            while end not in old:
                port = end, transport[f]
                assert port not in seen
                seen.add(port)
                mate, across = through[port]
                transport = compose(across, transport)
                end, gluing = table[mate, transport[f]]
                transport = compose(gluing, transport)
            if (cell, f) < (end, transport[f]):
                repaired.tetrahedron(index[cell]).join(f, repaired.tetrahedron(index[end]), R.Perm4(*transport))
    assert repaired.isValid() and repaired.isClosed()
    return repaired, index


def read_word(tri, restored, index, root, letters, contacts):
    """Sort two classes of anonymous old occurrences about the restored directed edge."""
    first, o, w, origin, successor = root
    tet = restored.tetrahedron(index[first])
    order = [em.simplex().vertex(em.vertices()[2]).index() for em in tet.edge(o, w).embeddings()]
    assert len(order) == len(set(order))
    start = order.index(tet.vertex(origin).index())
    order = order[start:] + order[:start]
    if order[1] != tet.vertex(successor).index():
        order = order[:1] + order[:0:-1]
    assert order[1] == tet.vertex(successor).index()
    position = {v: i for i, v in enumerate(order)}

    def sorted_tips(flags):
        numbered = []
        for c, k in flags:
            old_tip = restored.tetrahedron(index[c]).vertex(k).index()
            live_tip = tri.tetrahedron(c).vertex(k).index()
            numbered.append((position[old_tip], live_tip))
        return [v for i, v in sorted(numbered)]

    alphabet = sorted_tips(letters)
    assert len(set(alphabet)) == len(alphabet)
    return [alphabet.index(v) for v in sorted_tips(contacts)]


def polygon_book(n):
    tri = R.Triangulation3()
    tri.newTetrahedra(3*n)
    unpaired = {}
    for row in range(3):
        for slot in range(n):
            c = row*n + slot
            labels = (row, 3 + (slot+1) % n, (row+1) % 3, 3+slot)
            for f in range(4):
                face = tuple(labels[k] for k in other(f))
                key = frozenset(face)
                if key in unpaired:
                    j, h, peer = unpaired.pop(key)
                    positions = dict(zip(peer, other(h)))
                    perm = [h]*4
                    for k, v in zip(other(f), face):
                        perm[k] = positions[v]
                    tri.tetrahedron(c).join(f, tri.tetrahedron(j), R.Perm4(*perm))
                else:
                    unpaired[key] = c, f, face
    assert not unpaired
    return tri


# Each row gives the chosen target alias, four inner rim occurrences, and the annulus triangles.
CERTIFICATE = [
    (2, [(4,1,3),(63,2,3),(22,1,2),(25,1,2)], [(1,3),(3,3),(46,0),(43,3),(46,3),(64,0)]),
    (0, [(6,1,3),(99,2,3),(21,2,3),(27,1,2)], [(0,1),(6,3),(48,0),(21,1),(27,3),(99,1)]),
    (3, [(8,1,3),(135,2,3),(23,1,2),(29,1,2)], [(0,3),(3,1),(50,0),(21,3),(23,3),(42,3),(50,3),(135,1)]),
    (1, [(10,1,3),(175,2,3),(22,2,3),(31,1,2)], [(1,1),(7,3),(31,2),(28,3),(31,3),(43,1),(49,3),(176,0)]),
    (7, [(12,1,3),(215,2,3),(21,2,3),(33,1,2)], [(7,1),(12,3),(54,0),(28,1),(33,3),(215,1)]),
    (5, [(14,1,3),(251,2,3),(22,1,2),(35,1,2)], [(0,3),(5,1),(56,0),(21,3),(25,3),(42,3),(56,3),(251,1)]),
    (9, [(16,1,3),(291,2,3),(23,1,2),(37,1,2)], [(8,3),(13,3),(37,2),(34,3),(37,3),(51,1),(55,3),(292,0)]),
    (13,[(18,1,3),(331,2,3),(21,2,3),(39,1,2)], [(13,1),(18,3),(60,0),(34,1),(39,3),(331,1)]),
]


def verify(recognise=False):
    n, k = 21, 4
    tri = polygon_book(n)
    initial = facet_table(tri)
    word = [2, 0, 3, 1, 0, 2, 3, 0]
    letters = {(i, 3) for i in range(k)}
    contacts = set()
    cone_marks, pillow_marks = {}, {}
    for i, (alias, inner, fs) in enumerate(CERTIFICATE):
        s = k + 2*i
        wings = pillow_wings(tri, s, alias)
        cell, (o, u, w, g) = wings[0]
        tet = tri.tetrahedron(cell)
        O, W, U, G = (tet.vertex(j).index() for j in (o, w, u, g))
        X = tri.tetrahedron(2*n).vertex(0).index()
        K = tri.tetrahedron(s+1).vertex(3).index()
        mark_pillow(tri, cell, (O,W,U,G), False, pillow_marks)
        rims = [tri.tetrahedron(c).edge(roles[0],roles[2]).index() for c,roles in wings]
        annulus = [tri.tetrahedron(c).triangle(f).index() for c,f in fs]
        second_rim = [tri.tetrahedron(c).edge(a,b).index() for c,a,b in inner]
        base = tri.size()
        delta = fold(tri, annulus, rims, second_rim, (O,X,W,U,G,K))
        width = delta // 2
        assert delta == 2 * (len(annulus) + 10)
        tips = []
        for offset in (base, base + width):
            tips.append(tri.tetrahedron(offset).vertex(3).index())
            for tile in range(width):
                cone_marks[offset+tile] = tile if tile < len(fs) else None

        U, G = tri.tetrahedron(s).vertex(3).index(), tri.tetrahedron(s+1).vertex(3).index()
        tag = bank_pillow(tri,tips,U,G)
        U, G = tri.tetrahedron(s).vertex(3).index(), tri.tetrahedron(s+1).vertex(3).index()
        tips = [tri.tetrahedron(c).vertex(3).index() for c in (base,base+width)]
        mark_pillow(tri, tag, (U,G,*tips), True, pillow_marks)
        contacts.add((s+1,3))
        recovered, index = restore(tri, cone_marks, pillow_marks)
        assert facet_table(recovered) == initial
        assert read_word(tri,recovered,index,(0,0,2,3,1),letters,contacts) == word[:i+1]
        if recognise:
            reduced = R.Triangulation3(tri)
            reduced.simplify()
            assert reduced.isSphere()
    # Relabel the final cells to reverse their construction order. All local flags travel with them.
    total = tri.size()
    relocated = R.Triangulation3()
    relocated.newTetrahedra(total)
    def move(c):
        return total - 1 - c
    for (c, f), (d, perm) in facet_table(tri).items():
        if (c, f) < (d, perm[f]):
            relocated.tetrahedron(move(c)).join(f, relocated.tetrahedron(move(d)), R.Perm4(*perm))
    recon, index = restore(relocated, {move(c): flag for c, flag in cone_marks.items()},
                           {move(c): flag for c, flag in pillow_marks.items()})
    assert recon.isoSig() == recovered.isoSig()
    assert read_word(relocated, recon, index, (move(0), 0, 2, 3, 1),
                     {(move(c), f) for c, f in letters}, {(move(c), f) for c, f in contacts}) == word
    print(f'All {len(word)} prefixes recovered. Final size {tri.size()}. Word {word}.')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--recognise', action='store_true')
    verify(parser.parse_args().recognise)
