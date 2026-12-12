"""Read cap masks and true parameter pointers after decoding one physical sphere word."""

from verify_independent_book_page_cuts import assemble_cells
from verify_pillow_slit_words import TRIANGLE, decode, from_key, prepare, word
from verify_stellar_slit_words import IDENTITY, key


def capped(cells):
    _, _, rim = assemble_cells(cells)
    added = [("cone", *sorted(f)) for f in sorted(rim, key=lambda f: sorted(f))]
    tri, _, boundary = assemble_cells([*cells, *added])
    assert not boundary and tri.isSphere()
    queue = [(0, IDENTITY)]
    seen = {0: 0}
    for current, frame in queue:
        tet = tri.tetrahedron(current)
        for f in frame:
            other = tet.adjacentTetrahedron(f).index()
            if other not in seen:
                transport = tet.adjacentGluing(f)
                seen[other] = len(queue)
                queue.append((other, tuple(transport[c] for c in frame)))
    cap = [i >= len(cells) for i, _ in queue]
    role = [i == len(cells) - 1 for i, _ in queue]

    def pointer(i, corner):
        j = seen[i]
        return 4 * j + queue[j][1].index(corner)

    return key(tri, 0, IDENTITY), cap, role, pointer


def natural(n):
    body = format(n + 1, "b")
    return "0" * (len(body) - 1) + body


def main():
    # Two sides of the same old vertex in the second ball have different addresses.
    first = [(0, 1, 2, 3)]
    second = [*first, (0, 1, 2, 4)]
    records = [capped(first), capped(second)]
    zero, one = [record[0] for record in records]
    assert zero != one
    sizes = [len(raw) // 4 for raw in (zero, one)]
    flags = "".join(str(int(v)) for _, cap, role, _ in records for v in [*cap, *role])
    offset = 4 * sizes[0]
    inc = [offset + records[1][3](tet, 0) for tet in (0, 1)]
    assert inc[0] != inc[1]
    # type 0 = parameter corner, 1 = component, 2 = slot, 3 = null.
    references = [(0, inc[0]), (0, inc[1]), (1, 1), (2, 4), (2, 3), (3, 0)]
    width = max(4 * sum(sizes), len(references)).bit_length()
    payload = flags + natural(len(references))
    payload += "".join(format(t, "02b") + format(n, f"0{width}b") for t, n in references)
    components = [zero, one]  # Both real components are themselves binary symbols.
    letters = [one, one, zero, *components, *((zero, one)[int(b)] for b in payload)]
    tri, i, frame = word(list(map(prepare, letters)), [TRIANGLE] * len(letters), TRIANGLE)
    assert tri.isValid() and tri.isClosed() and tri.isSphere()
    assert tri.size() == sum(len(raw) // 4 + 4 for raw in letters)
    relabel = tri.randomiseLabelling(False)
    decoded, _, _ = decode(tri, relabel.simpImage(i),
                           tuple(relabel.facetPerm(i)[c] for c in frame))

    q = next(i for i, value in enumerate(decoded) if value == zero)
    assert all(v == one for v in decoded[:q]) and q == len(components)
    material = decoded[q + 1:2 * q + 1]
    fields = "".join(str((zero, one).index(v)) for v in decoded[2 * q + 1:])
    recovered = []
    for raw in material:
        ball = from_key(raw)
        n = ball.size()
        cap, role, fields = fields[:n], fields[n:2*n], fields[2*n:]
        kept = [i for i in range(n) if cap[i] == "0"]
        assert sum(role[i] == "1" for i in kept) == 1 and role.count("1") == 1
        old_to_new = {old: j for j, old in enumerate(kept)}
        for j in reversed(range(n)):
            if cap[j] == "1":
                ball.removeTetrahedronAt(j)
        assert ball.isBall()
        recovered.append((ball, old_to_new, n, kept.index(role.index("1"))))
    prefix = fields.index("1")
    h = int(fields[prefix:2*prefix+1], 2) - 1
    fields = fields[2*prefix+1:]
    width = max(4 * sum(n for _, _, n, _ in recovered), h).bit_length()
    parsed = []
    for _ in range(h):
        parsed.append((int(fields[:2], 2), int(fields[2:2+width], 2)))
        fields = fields[2+width:]
    assert parsed == references and not fields

    addresses = []
    ball, mapping, _, marked = recovered[1]
    for _, ptr in parsed[:2]:
        tet, corner = divmod(ptr - 4 * recovered[0][2], 4)
        addresses.append((mapping[tet], corner))
    assert {a for a, _ in addresses} == {0, 1} and addresses[1][0] == marked
    corners = [ball.tetrahedron(a).vertex(b).index() for a, b in addresses]
    assert corners[0] == corners[1]
    assert parsed[3] == (2, 4) and parsed[4] == (2, 3)
    print(f"Decoded {len(letters)} sphere letters, two capped balls, six typed slots and two distinct flags at one vertex.")


if __name__ == "__main__":
    main()
