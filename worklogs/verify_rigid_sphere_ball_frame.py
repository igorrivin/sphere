"""Read the five-tetrahedron rigid ball and exhaust the cuts of its capped chamber dual."""

from itertools import combinations
from regina import engine as regina


def require(condition, reason):
    if not condition:
        raise AssertionError(reason)


def verify():
    ball = regina.Triangulation3.fromIsoSig("fLLIcbdedeabaft")
    require(ball.size() == 5 and ball.isBall() and ball.countVertices() == 3, "ball topology")
    require(len(ball.findAllIsomorphisms(ball)) == 1, "ball has a symmetry")
    exits = []
    edges = []
    for face in ball.triangles():
        vertices = {face.vertex(i).index() for i in range(3)}
        chambers = tuple(emb.simplex().index() for emb in face.embeddings())
        if face.isBoundary():
            require(len(vertices) == 3 and len(chambers) == 1, "folded boundary triangle")
            exits += list(chambers)
        else:
            edges.append(chambers)
    require(len(exits) == 2 and ball.countBoundaryTriangles() == 2, "wrong triangular boundary")
    edges.append(tuple(exits))
    cuts = []
    for size in range(1, 5):
        for side in combinations(range(5), size):
            cuts.append(sum((u in side) != (v in side) for u, v in edges))
    require(min(cuts) == 4, "capped dual cut")
    print("Five-tetrahedron ball, trivial automorphism group, twelve boundary frames, capped dual minimum cut four")


if __name__ == "__main__":
    verify()
