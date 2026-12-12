"""Verify upper-end stalls against the chosen gap in complete two-clock histories."""

from collections import Counter


def distance(x, y, t):
    return min((x - y) % t, (y - x) % t)


def proposals(size):
    return {(i, j) for i in range(size) for j in range(max(0, i - 1), min(size, i + 2))}


def step(left, right, gap, radius):
    t = len(left)
    rotated = right[1:] + right[:1]
    new_left = left[: gap + 1] + [t] + left[gap + 1 :]
    new_right = rotated[: gap + 1] + [t] + rotated[gap + 1 :]
    pairs = proposals(t)
    new_positions = (
        {v: i for i, v in enumerate(new_left)},
        {v: i for i, v in enumerate(new_right)},
    )
    eligible = set()
    stalls = []
    charges = Counter()
    for a, b in pairs:
        x, y = left.index(a), right.index(b)
        d = (x - y) % t
        u = (d + 1) % t
        y_rot = rotated.index(b)
        supports = {
            g
            for g in range(t)
            if max(distance(x, g, t), distance(y_rot, g, t)) <= radius
        }
        eligible.update(supports)
        assert not supports or min(u, t - u) <= 2 * radius
        assert len(supports) <= 2 * radius + 1
        new_d = (new_positions[0][a] - new_positions[1][b]) % (t + 1)
        paid = (gap - y_rot) % t < u
        assert new_d == (u + paid if u else 0)
        if u == 0:
            charges["wrap"] += 1
        elif u <= 2 * radius:
            charges["lower"] += 1
        elif t - u <= 2 * radius:
            if paid:
                charges["upper_drop"] += 1
            else:
                charges["stall"] += 1
                stalls.append(x)
                assert (gap - x) % t < t - u
    assert len(stalls) <= 3 * (2 * radius + 1)
    return new_left, new_right, len(eligible), charges


def main():
    checks = 0
    for radius in (0, 1, 2):
        stack = [([0], [0], 0, Counter())]
        while stack:
            left, right, seen, charge = stack.pop()
            t = len(left)
            for gap in range(t):
                new_l, new_r, eligible, new_charge = step(left, right, gap, radius)
                total = charge + new_charge
                visits = seen + eligible
                assert visits <= (2 * radius + 1) * sum(total.values())
                assert total["stall"] <= 3 * (2 * radius + 1) * t
                if t < 7:
                    stack.append((new_l, new_r, visits, total))
                else:
                    checks += 1
    print(
        f"Exact displacement, stall charging and gap counts passed on {checks} complete histories"
    )


if __name__ == "__main__":
    main()
