"""Replay physical tetrahedral flips, retreats and private cusp ports using Regina."""

from regina import engine as regina

from verify_shared_surface_chart_catalogue import canonical, neighbours, polygon_chart


def require(condition, message):
    if not condition:
        raise ValueError(message)


def boundary_signature(triangulation):
    return triangulation.boundaryComponent(0).build().isoSig()


def flippable(edge):
    ends = edge.front(), edge.back()
    faces = [end.simplex().triangle(end.vertices()[opposite])
             for end, opposite in zip(ends, (3, 2))]
    return faces[0] != faces[1]


def gallery(genus):
    stack = regina.Example3.handlebody(genus)
    initial_size = stack.size()
    root = boundary_signature(stack)
    directions = []
    for edge in stack.edges():
        if edge.isBoundary():
            representative = edge.front()
            directions.append((representative.simplex().index(), representative.face()))
    seen = {root}
    arrivals = {root: (0, 0)}

    def active(index):
        tet, e = directions[index]
        return stack.tetrahedron(tet).edge(e)

    def flip(index):
        edge = active(index)
        require(edge.isBoundary(), "lost the active copy of a diagonal")
        tetrahedron = stack.layerOn(edge)
        directions[index] = tetrahedron.index(), 5
        require(stack.countVertices() == 1 and stack.isValid(), "invalid layer or new vertex")
        return tetrahedron.index()

    def visit(current):
        for i in range(len(directions)):
            edge = active(i)
            if not flippable(edge):
                continue
            copy = regina.Triangulation3(stack)
            copy.layerOn(copy.edge(edge.index()))
            target = boundary_signature(copy)
            if target in seen:
                continue
            seen.add(target)
            entered = flip(i)
            require(boundary_signature(stack) == target, "wrong physical diagonal")
            arrivals[target] = (entered, 0)
            visit(target)
            flip(i)
            require(boundary_signature(stack) == current, "inverse gave a different chart")

    visit(root)
    # Duplicate a root occurrence with an actual flip and inverse, including genus one.
    chosen = next(i for i in range(len(directions)) if flippable(active(i)))
    flip(chosen)
    last = flip(chosen)
    require(boundary_signature(stack) == root, "the repeat excursion changed the root")
    require(len(set(arrivals.values()) | {(last, 0)}) == len(seen)+1, "two ports coincide")
    require(stack.size() == initial_size+2*len(seen), "incorrect sparse volume")
    require(stack.recogniseHandlebody() == genus, "the gallery changed the handlebody")
    return stack, len(seen)


def sew(left, right, boundary_map):
    gluing = []
    for i in range(left.countBoundaryTriangles()):
        a = left.boundaryComponent(0).triangle(i).embedding(0)
        b = right.boundaryComponent(0).triangle(boundary_map.simpImage(i)).embedding(0)
        perm = b.vertices()*regina.Perm4.extend(boundary_map.facetPerm(i))*a.vertices().inverse()
        gluing.append((a.simplex().index(), a.face(), left.size()+b.simplex().index(), perm))
    result = regina.Triangulation3(left)
    result.insertTriangulation(right)
    for tet, face, other, perm in gluing:
        result.tetrahedron(tet).join(face, result.tetrahedron(other), perm)
    return result


def unoriented_count(genus):
    root = polygon_chart(genus)
    todo = [root]
    seen = {root}
    absolute = set()
    while todo:
        chart = todo.pop()
        reverse = [(i, i+2, i+1) for i in range(0, len(chart), 3)]
        absolute.add(min(chart, canonical(chart, reverse)))
        for other in neighbours(chart):
            if other not in seen:
                seen.add(other)
                todo.append(other)
    return len(absolute)


def main():
    for genus in (1, 2):
        stack, count = gallery(genus)
        require(count == unoriented_count(genus), "missed a modular chart in the physical gallery")
        print(f"genus {genus}, {count} unoriented chart(s), {stack.size()} tetrahedra in the capped-on-one-side gallery")
        if genus == 1:
            cap = regina.Triangulation3()
            cap.insertLayeredSolidTorus(0, 1)
            isos = stack.boundaryComponent(0).build().findAllIsomorphisms(cap.boundaryComponent(0).build())
            candidates = [sew(stack, cap, iso) for iso in isos]
            sphere = next(tri for tri in candidates if tri.isValid() and tri.isSphere())
            require(sphere.countVertices() == 1, "more than one corner sphere")
            link = sphere.vertex(0).buildLink()
            require(link.eulerChar() == 2 and link.isClosed(), "cusp is not a sphere")
            require(link.size() == 4*sphere.size(), "missing a private corner triangle")
            print(f"closed source has {sphere.size()} tetrahedra and a {link.size()}-triangle corner sphere")


if __name__ == "__main__":
    main()
