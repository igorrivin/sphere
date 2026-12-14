"""Recover candidate station orders of a fixed-D chronological write from its edge graph."""


def path_orders(group, neighbours):
    ends = [v for v in group if len(neighbours[v] & group) == 1]
    if len(ends) != 2:
        return
    for start in ends:
        order = [start]
        seen = {start}
        while choices := (neighbours[order[-1]] & group) - seen:
            if len(choices) > 1:
                break
            nxt, = choices
            seen.add(nxt)
            order.append(nxt)
        if seen == group and order[-1] in ends:
            yield order


def indexed_charts(tri, *, opposite_rank=None):
    """Try the two roles for the opposite pole and the two numerical path orientations."""
    neighbours = {v.index(): set() for v in tri.vertices()}
    for edge in tri.edges():
        a, b = (edge.vertex(i).index() for i in (0, 1))
        if a != b:
            neighbours[a].add(b)
            neighbours[b].add(a)
    ranked = sorted(neighbours, key=lambda v: len(neighbours[v]), reverse=True)
    high = set(ranked[:5])
    assert len(neighbours[ranked[2]]) > len(neighbours[ranked[3]])
    assert len(neighbours[ranked[4]]) > len(neighbours[ranked[5]])
    candidates = high - set(ranked[:3]) if opposite_rank is None else [ranked[opposite_rank]]
    for opposite in candidates:
        stations = neighbours[opposite] - high
        centres = neighbours.keys() - high - stations
        if any(len(neighbours[v] & stations) != 1 for v in centres):
            continue
        for rail in path_orders(stations, neighbours):
            position = {v: i for i, v in enumerate(rail, 1)}
            sites = {v: position[next(iter(neighbours[v] & stations))] for v in centres}
            if len(set(sites.values())) == len(centres):
                yield sites, centres, neighbours


def clock_orders(tri):
    """Return compatible words at width at least five and length at least two."""
    orders = set()
    for sites, centres, neighbours in indexed_charts(tri):
        for clock in path_orders(centres, neighbours):
            orders.add(tuple(sites[v] for v in clock))
    assert 1 <= len(orders) <= 8
    return orders


def indexed_parent_trees(tri):
    """Read unrooted trees in station coordinates when there are two spare stations."""
    trees = set()
    for sites, centres, neighbours in indexed_charts(tri):
        edges = tuple(sorted(tuple(sorted((sites[v], sites[w]))) for v in centres
                             for w in neighbours[v] & centres if v < w))
        if len(edges) != len(centres) - 1:
            continue
        seen = set()
        pending = [next(iter(centres))]
        while pending:
            v = pending.pop()
            if v in seen:
                continue
            seen.add(v)
            pending.extend((neighbours[v] & centres) - seen)
        if seen == centres:
            trees.add((tuple(sorted(sites.values())), edges))
    assert 1 <= len(trees) <= 4
    return trees
