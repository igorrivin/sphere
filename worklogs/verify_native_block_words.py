"""Read based free words on the true edges of a calibrated two-end block stock."""

from collections import defaultdict
from itertools import combinations

from verify_two_end_block_switches import R, at, between, switched_blocks
from verify_two_ended_spherical_tile import SIGNATURE, port_pairs


def reverse(word):
    return tuple(-i for i in reversed(word))


def reduce_word(word):
    stack = []
    for letter in word:
        if stack and stack[-1] == -letter:
            stack.pop()
        else:
            stack.append(letter)
    return tuple(stack)


def induced_piece(tri, tetrahedra):
    local = {k: i for i, k in enumerate(tetrahedra)}
    piece = R.Triangulation3()
    piece.newTetrahedra(len(local))
    for k, i in local.items():
        tet = tri.tetrahedron(k)
        for f in range(4):
            j = tet.adjacentTetrahedron(f).index()
            p = tet.adjacentGluing(f)
            if j in local and (k, f) < (j, p[f]):
                piece.tetrahedron(i).join(f, piece.tetrahedron(local[j]), p)
    return piece, local


def cut_block_gaps(tri, permutation, blocks):
    """Bisect the old polygon edges precisely at boundaries between blocks."""
    n = len(permutation)
    donor = [blocks[permutation.index(i)] for i in range(n)]
    split = R.Triangulation3()
    pieces, parents = [], []
    halves, outside = defaultdict(list), {}
    for tet in tri.tetrahedra():
        i = tet.index()
        if i < 8*n:
            indices = blocks if i < 4*n else donor
            a, b = indices[i % n], indices[(i+1) % n]
            owners = [a] if a == b else [a, b]
        else:
            slot = (i-8*n)//12 if i < 20*n else (i-20*n)//8
            owners = [blocks[slot]]
        ends = (1, 3) if len(owners) == 2 else ()
        for owner, replace in zip(owners, ends or (None,)):
            corners = tuple(4 if j == replace else j for j in range(4))
            child = split.newTetrahedron()
            parents.append((i, corners))
            pieces.append(owner)
            for f in range(4):
                support = frozenset(corners[j] for j in range(4) if j != f)
                expanded = (support-{4}) | (set(ends) if 4 in support else set())
                port = child, f, corners
                if len(expanded) == 4:
                    halves[i].append(port)
                else:
                    old_f, = set(range(4))-expanded
                    outside[i, old_f, support] = port

    def join(first, second, take):
        a, f, ac = first
        b, g, bc = second
        if a.adjacentTetrahedron(f) is None:
            a.join(f, b, R.Perm4(*(g if j == f else bc.index(take(ac[j])) for j in range(4))))

    for first, second in halves.values():
        join(first, second, lambda j: j)
    for (i, f, support), first in outside.items():
        tet = tri.tetrahedron(i)
        p = tet.adjacentGluing(f)

        def take(j):
            return 4 if j == 4 else p[j]

        second = outside[tet.adjacentTetrahedron(f).index(), p[f], frozenset(map(take, support))]
        join(first, second, take)
    assert split.isValid() and split.isClosed()
    return split, pieces, parents


def capped_guard(split, pieces, cap_pairings):
    # Compress every data cylinder along its middle sphere. Each of the two
    # cap balls then flattens to its port disk. Transport the full facet maps.
    guard, local = induced_piece(split, [i for i, p in enumerate(pieces) if p < 0])
    visited = set()
    for start, j in local.items():
        new_tet = guard.tetrahedron(j)
        for f in range(4):
            if new_tet.adjacentTetrahedron(f) is not None:
                continue
            tet = split.tetrahedron(start)
            p = tet.adjacentGluing(f)
            k = tet.adjacentTetrahedron(f).index()
            while k not in local:
                assert (k, p[f]) not in visited
                visited.add((k, p[f]))
                other, change = cap_pairings[k, p[f]]
                p = change*p
                visited.add((other, p[f]))
                tet = split.tetrahedron(other)
                side = p[f]
                k = tet.adjacentTetrahedron(side).index()
                p = tet.adjacentGluing(side)*p
            new_tet.join(f, guard.tetrahedron(local[k]), p)
    assert visited == set(cap_pairings)
    assert guard.isValid() and guard.isClosed() and guard.size() == 64
    return guard


def block_words(tri, permutation, size):
    """Return signed words in native edge orientation, and the compressed guard."""
    blocks = [-1] + [j for j in range(size) for _ in range(3)] + [-1]
    split, pieces, parents = cut_block_gaps(tri, permutation, blocks)
    local_words = defaultdict(dict)
    canonical = R.Triangulation3.fromIsoSig(SIGNATURE)
    port_charts = port_pairs(canonical, 0)+port_pairs(canonical, 1)
    cap_pairings = {}
    for owner in range(-1, size):
        ids = [k for k, i in enumerate(pieces) if i == owner]
        piece, local = induced_piece(split, ids)
        sides = {}
        if owner >= 0:
            signature, to_canonical = piece.isoSigDetail()
            assert signature == SIGNATURE
            native = to_canonical.inverse()
            split_number = {j: k for k, j in local.items()}
            for a, f, b, change in port_charts:
                i, j = split_number[native.simpImage(a)], split_number[native.simpImage(b)]
                ca, cb = native.facetPerm(a), native.facetPerm(b)
                transport = cb*change*ca.inverse()
                cap_pairings[i, ca[f]] = j, transport
                cap_pairings[j, cb[change[f]]] = i, transport.inverse()
            source_end, = {piece.tetrahedron(j).triangle(f).boundaryComponent().index()
                           for k, j in local.items() if parents[k][0] < 4*len(permutation)
                           for f in range(4) if piece.tetrahedron(j).adjacentTetrahedron(f) is None}
            sides = {v.index(): int(v.boundaryComponent() is not None
                                    and v.boundaryComponent().index() != source_end)
                     for v in piece.vertices()}
        for k, j in local.items():
            old, corners = parents[k]
            tet = piece.tetrahedron(j)
            for a, b in combinations(range(4), 2):
                diff = sides[tet.vertex(b).index()]-sides[tet.vertex(a).index()] if owner >= 0 else 0
                word = (diff*(owner+1),) if diff else ()
                g, h = corners[a], corners[b]
                assert local_words[old].get((g, h), word) == word
                local_words[old][g, h] = word
                local_words[old][h, g] = reverse(word)
    words = {}
    for k, row in local_words.items():
        tet = tri.tetrahedron(k)
        for j in range(6):
            p = tet.edgeMapping(j)
            a, b = p[0], p[1]
            word = row[a, b] if (a, b) in row else reduce_word(row[a, 4]+row[4, b])
            edge = tet.edge(j).index()
            assert words.get(edge, word) == word
            words[edge] = word
    for face in tri.triangles():
        em = face.embedding(0)
        tet, p = em.simplex(), em.vertices()
        boundary = ()
        for i in range(3):
            a, b = p[i], p[(i+1) % 3]
            edge = tet.edge(a, b)
            word = words[edge.index()]
            boundary += word if tet.edgeMapping(R.Edge3.edgeNumber[a][b])[0] == a else reverse(word)
        assert not reduce_word(boundary)
    return words, capped_guard(split, pieces, cap_pairings)


if __name__ == '__main__':
    guard_signature = None
    for order in ([0, 1, 2], [0, 1, 3, 4, 2], [8, 6, 3, 0, 5, 2, 7, 4, 1]):
        tri, coords, _, permutation, *_ = switched_blocks(order)
        size = len(order)
        words, guard = block_words(tri, permutation, size)
        if guard_signature is None:
            guard_signature = guard.isoSig()
        assert guard.isoSig() == guard_signature
        guard.simplify()
        assert guard.isSphere()
        d = at(tri, coords[2])
        gaps = [words[e.index()] for e in between(tri, d, d) if words[e.index()]]
        assert gaps == [(-1,)]+[(-i, i-1) for i in range(2, size+1)]+[(size,)]
        print(f'{size} blocks, spherical compressed guard, {len(words)} true-edge words verified.')
