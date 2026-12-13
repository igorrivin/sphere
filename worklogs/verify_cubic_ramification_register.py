"""Recover each permutation from a renumbered, simple, cubic incidence graph."""

from itertools import permutations
from random import Random


def require(condition, description):
    if not condition:
        raise ValueError(description)


def build(perm):
    k = len(perm)
    graph = [set() for _ in range(2 * k)]

    def join(a, b):
        require(a != b and b not in graph[a], "not a simple edge")
        graph[a].add(b)
        graph[b].add(a)

    def replace(start, end, copies):
        previous = start
        for _ in range(copies):
            base = len(graph)
            graph.extend(set() for _ in range(14))
            for line in range(7):
                for offset in (0, 1, 3):
                    point = (line + offset) % 7
                    if (point, line) != (0, 0):
                        join(base + point, base + 7 + line)
            join(previous, base)
            previous = base + 7
        join(previous, end)

    for i, target in enumerate(perm):
        replace(i, k + i, 4 if i == 0 else 1)
        replace(k + i, (i + 1) % k, 5 if i == 0 else 2)
        replace(i, k + target, 3)
    require(len(graph) == 86 * k + 84, "incorrect arity")
    require(all(len(row) == 3 for row in graph), "incorrect degree")
    return graph


def decode(graph):
    def on_six_cycle(start):
        def extend(v, path):
            if len(path) == 6:
                return start in graph[v]
            return any(extend(w, path | {w}) for w in graph[v] if w not in path)
        return extend(start, {start})

    original = {v for v in range(len(graph)) if not on_six_cycle(v)}
    unseen = set(range(len(graph))) - original
    skeleton = {v: {} for v in original}
    marks = {}
    while unseen:
        todo = [unseen.pop()]
        outside = set()
        size = 0
        while todo:
            v = todo.pop()
            size += 1
            outside.update(graph[v] & original)
            fresh = graph[v] & unseen
            unseen.difference_update(fresh)
            todo.extend(fresh)
        require(len(outside) == 2 and size in (14, 28, 42, 56, 70), "bad terminals")
        a, b = outside
        copies = size // 14
        colour = copies if copies <= 3 else copies - 3
        skeleton[a][colour] = b
        skeleton[b][colour] = a
        if copies >= 4:
            require(copies not in marks, "duplicate mark")
            marks[copies] = outside
    common, = marks[4] & marks[5]
    left = skeleton[common][1]
    left_order, right_order = [], []
    for _ in range(len(original) // 2):
        left_order.append(left)
        right = skeleton[left][1]
        right_order.append(right)
        left = skeleton[right][2]
    numbers = {v: i for i, v in enumerate(right_order)}
    return tuple(numbers[skeleton[v][3]] for v in left_order)


if __name__ == "__main__":
    rng = Random(729)
    counted = 0
    for k in range(2, 6):
        for perm in permutations(range(k)):
            graph = build(perm)
            labels = list(range(len(graph)))
            rng.shuffle(labels)
            renamed = [set() for _ in graph]
            for v, row in enumerate(graph):
                renamed[labels[v]] = {labels[w] for w in row}
            require(decode(renamed) == perm, "unlabelled graph lost the permutation")
            counted += 1
    print(f"Recovered all {counted} permutations through five pairs after vertex renumbering.")
