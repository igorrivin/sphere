"""Decide orientable compatible planar link rotations on an oriented triangle list.

The input JSON contains vertices (a count), edges (ordered endpoint pairs),
and faces (cyclic lists of three [edge id, sign] entries, directions +/-1).
A positive result includes the cyclic side-occurrence orders at the two germs
of each edge. Occurrence 3*f+j is side j of face f; germ 2*e is the tail.
"""
import argparse
import json
import subprocess
from pathlib import Path


def link_edges(complex_data):
    vertex_count = complex_data["vertices"]
    edges = complex_data["edges"]
    corners = []
    if not isinstance(vertex_count, int) or vertex_count < 0:
        raise ValueError("vertices must be a nonnegative count")
    for endpoints in edges:
        if len(endpoints) != 2 or any(v not in range(vertex_count) for v in endpoints):
            raise ValueError("invalid edge endpoint")
    for f, boundary in enumerate(complex_data["faces"]):
        if len(boundary) != 3:
            raise ValueError(f"face {f} is not triangular")
        starts = []
        ends = []
        for j, (e, sign) in enumerate(boundary):
            if e not in range(len(edges)) or sign not in (1, -1):
                raise ValueError(f"invalid boundary occurrence {f}, {j}")
            side = 3 * f + j
            start = int(sign == -1)
            starts.append((2 * e + start, side))
            ends.append((2 * e + 1 - start, side))
        for j in range(3):
            a, side_a = ends[j - 1]
            b, side_b = starts[j]
            if edges[a // 2][a % 2] != edges[b // 2][b % 2]:
                raise ValueError(f"boundary of face {f} does not close at corner {j}")
            corners.append((a, side_a, b, side_b))
    return corners


def cyclic_normal_form(order):
    if not order:
        return []
    start = order.index(min(order))
    return order[start:] + order[:start]


def verify(edge_count, corners, orders, pipes=None):
    if len(orders) != 2 * edge_count:
        raise ValueError("wrong number of germ rotations")
    across = {}
    neighbours = [set() for _ in orders]
    for a, slot_a, b, slot_b in corners:
        left, right = (a, slot_a), (b, slot_b)
        if left in across or right in across or left == right:
            raise ValueError("corner dart occurs more than once")
        across[left], across[right] = right, left
        neighbours[a].add(b)
        neighbours[b].add(a)
    clockwise = {}
    for germ, order in enumerate(orders):
        if len(set(order)) != len(order):
            raise ValueError("repeated slot in a rotation")
        for i, slot in enumerate(order):
            clockwise[germ, slot] = (germ, order[(i + 1) % len(order)])
    if clockwise.keys() != across.keys():
        raise ValueError("rotation omits or adds a corner dart")
    for e in range(edge_count) if pipes is None else pipes:
        if cyclic_normal_form(orders[2 * e]) != cyclic_normal_form(orders[2 * e + 1][::-1]):
            raise ValueError(f"pipe at edge {e} fails its reversed cyclic order")
    component = {}
    sizes = []
    for first in range(len(orders)):
        if first in component:
            continue
        cc = len(sizes)
        vertices = 0
        darts = 0
        pending = [first]
        component[first] = cc
        while pending:
            v = pending.pop()
            vertices += 1
            darts += len(orders[v])
            for u in neighbours[v]:
                if u not in component:
                    component[u] = cc
                    pending.append(u)
        sizes.append([vertices, darts // 2, int(darts == 0)])
    unseen = set(across)
    while unseen:
        dart = next(iter(unseen))
        sizes[component[dart[0]]][2] += 1
        while dart in unseen:
            unseen.remove(dart)
            dart = clockwise[across[dart]]
    if any(v - e + f != 2 for v, e, f in sizes):
        raise ValueError("witness has a positive-genus link component")
    return len(sizes)


def solve(data, executable, pipes=None):
    corners = link_edges(data)
    edge_count = len(data["edges"])
    lines = [f"{edge_count} {len(corners)}"]
    lines.extend(" ".join(map(str, corner)) for corner in corners)
    command = [str(executable)]
    if pipes is not None:
        if any(e not in range(edge_count) for e in pipes):
            raise ValueError("invalid pipe index")
        command.extend(["--pipes", *map(str, pipes)])
    completed = subprocess.run(
        command, input="\n".join(lines) + "\n",
        text=True, capture_output=True, check=True,
    )
    output = completed.stdout.splitlines()
    if output == ["NO"]:
        return {"compatible": False}
    if not output or output[0] != "YES":
        raise RuntimeError(f"unexpected solver output: {completed.stdout[:120]!r}")
    orders = [list(map(int, line.split())) for line in output[1:]]
    count = verify(edge_count, corners, orders, pipes)
    return {"compatible": True, "link_components": count, "rotations": orders}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--solver", type=Path, required=True)
    parser.add_argument("--pipes", nargs="*", type=int,
                        help="enforce only these edge pipes, for locating an obstruction")
    args = parser.parse_args()
    print(json.dumps(solve(json.loads(args.input.read_text()), args.solver, args.pipes)))
