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


def clock_orders(tri):
    """Return all compatible words for stocks of width at least five and length at least two."""
    neighbours = {v.index(): set() for v in tri.vertices()}
    for edge in tri.edges():
        a, b = (edge.vertex(i).index() for i in (0, 1))
        if a != b:
            neighbours[a].add(b)
            neighbours[b].add(a)
    ranked = sorted(neighbours, key=lambda v: len(neighbours[v]), reverse=True)
    high = {v for v in neighbours if len(neighbours[v]) > 7}
    assert len(high) == 5 and len(neighbours[ranked[2]]) > len(neighbours[ranked[3]])
    orders = set()
    for opposite in high - set(ranked[:3]):
        stations = neighbours[opposite] - high
        centres = neighbours.keys() - high - stations
        if any(len(neighbours[v] & stations) != 1 for v in centres):
            continue
        for rail in path_orders(stations, neighbours):
            position = {v: i for i, v in enumerate(rail, 1)}
            for clock in path_orders(centres, neighbours):
                orders.add(tuple(position[next(iter(neighbours[v] & stations))] for v in clock))
    assert 1 <= len(orders) <= 8
    return orders
