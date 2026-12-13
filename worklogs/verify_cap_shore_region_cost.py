"""Compare the cap-region graph and its feedback-disk repair to simplicial homology."""

from collections import defaultdict

from cap_region_chords import region_cost
from verify_connector_support_homology import chain_data, triangle_data
from verify_pairing_loops_on_the_gu_rim import registered_sphere


class Components:
    def __init__(self, items):
        self.parent = {x: x for x in items}
        self.count = len(self.parent)

    def root(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def merge(self, x, y):
        x, y = self.root(x), self.root(y)
        if x == y:
            return False
        self.parent[y] = x
        self.count -= 1
        return True


def check(matching, order=None):
    if order is None:
        order = tuple(range(len(matching)))
    tri, lengths = registered_sphere(matching, order)
    offset = 24 * len(matching)
    structural = set(range(offset))
    caps = {}
    for i, length in enumerate(lengths):
        structural.update(range(offset, offset + 64))
        offset += 64
        caps.update({j: i for j in range(offset, offset + 2 * length)})
        offset += 2 * length
        structural.update(range(offset, offset + 4))
        offset += 4
    assert offset == tri.size()
    apex = tri.tetrahedron(min(caps)).vertex(0)
    assert all(tri.tetrahedron(t).vertex(0) == apex for t in caps)

    link, inclusion = apex.buildLink(), apex.buildLinkInclusion()
    cells = [inclusion.simpImage(j) for j in range(link.size())]
    present = {j for j, t in enumerate(cells) if t in structural}
    vertices = {link.triangle(j).vertex(i).index() for j in present for i in range(3)}
    support = Components(vertices)
    for j in present:
        a, b, c = [link.triangle(j).vertex(i).index() for i in range(3)]
        support.merge(a, b)
        support.merge(a, c)

    adjacent = Components(j for j in range(link.size()) if j not in present)
    for j in adjacent.parent:
        for facet in range(3):
            other = link.triangle(j).adjacentSimplex(facet).index()
            if other in adjacent.parent:
                adjacent.merge(j, other)
    incidence = defaultdict(dict)
    for j in adjacent.parent:
        t = cells[j]
        core_edge = tri.tetrahedron(t).edge(0, 3).index()
        bank = incidence[caps[t]]
        region = adjacent.root(j)
        assert bank.setdefault(core_edge, region) == region

    graph = Components({adjacent.root(j) for j in adjacent.parent})
    feedback = set()
    for i in sorted(incidence, key=lengths.__getitem__, reverse=True):
        a, b = incidence[i].values()
        if not graph.merge(a, b):
            feedback.add(i)
    prediction = support.count - 1 + len(matching) - adjacent.count + graph.count
    faces = {tri.tetrahedron(j).triangle(f).index() for j in structural for f in range(4)}
    edges, boundaries = triangle_data(tri)
    rank = chain_data(tri, faces, edges, boundaries)[-1]
    assert rank == prediction and rank == support.count - 1 + len(feedback)
    equators = {tri.tetrahedron(t).triangle(0).index() for t, i in caps.items() if i in feedback}
    assert len(equators) == sum(lengths[i] for i in feedback)
    assert chain_data(tri, faces | equators, edges, boundaries)[-1] == support.count - 1
    assert region_cost(matching, order) == (tuple(lengths), adjacent.count, graph.count,
                                             len(equators))
    return support.count, adjacent.count, graph.count, rank, len(equators)


if __name__ == '__main__':
    for matching in ((1, 3, 0, 2), (0, 3, 1, 4, 2)):
        print(f'{matching}: components of the support, regions, components of the region graph, '
              f'initial rank, repair triangles = {check(matching)}', flush=True)
    print('Non-chronological source order:', check((1, 2, 0), (2, 0, 1)), flush=True)
