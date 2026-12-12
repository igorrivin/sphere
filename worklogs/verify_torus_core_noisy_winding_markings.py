"""Check the homology readout with independent errors and changes of seam caps."""

from itertools import permutations, product
from random import Random


def move(vector, expansion):
    x, y = vector
    return expansion * x + (expansion - 1) * y, x + y


def read_hopf_linking(windings, expansion):
    x, y = 0, 0
    for b, a in reversed(windings):
        x, y = move((x, y), expansion)
        x += b
        y -= a
    return x, y


def weights(length, expansion):
    seq = []
    previous = value = 1
    for _ in range(length):
        seq.append(value)
        previous, value = value, (expansion + 1) * value - previous
    return seq


def decode(linking, seq, amplitude):
    result = []
    for value in reversed(seq):
        digit = (2 * linking + value) // (2 * value)
        linking -= digit * value
        result.append((2 * digit + amplitude) // (2 * amplitude))
    assert linking == 0
    return tuple(reversed(result))


def verify(word, alphabet, noise, rng):
    amplitude = 6 * noise + 1
    expansion = 2 * (amplitude + 3 * noise) + 2
    seq = weights(len(word), expansion)
    saved = []
    for symbol in range(alphabet):
        bits = tuple(int(symbol == occurrence) for occurrence in word)
        windings = [(amplitude * bit + rng.randint(-noise, noise), rng.randint(-noise, noise))
                    for bit in bits]
        hopf_pair = read_hopf_linking(windings, expansion)
        link = hopf_pair[0]
        assert decode(link, seq, amplitude) == bits
        original = windings.copy()
        # A cap class z added on the high-side chart gives A z
        # on the lower chart and -z on the upper chart.
        for t in range(len(word) - 1):
            x, y = (rng.randint(-20, 20) for _ in range(2))
            dx, dy = move((x, y), expansion)
            b, a = windings[t]
            windings[t] = b + dx, a - dy
            b, a = windings[t + 1]
            windings[t + 1] = b - x, a + y
        assert read_hopf_linking(windings, expansion) == hopf_pair
        for t in reversed(range(1, len(word))):
            b, a = windings[t]
            goal_b, goal_a = original[t]
            winding_change = move((b - goal_b, goal_a - a), expansion)
            windings[t] = original[t]
            b, a = windings[t - 1]
            windings[t - 1] = b + winding_change[0], a - winding_change[1]
        assert windings == original
        saved.append(link)
    rng.shuffle(saved)
    # A prefix with each symbol once recovers the association to physical
    # components even after erasing their names.
    if tuple(word[:alphabet]) == tuple(range(alphabet)):
        out = [None] * len(word)
        for link in saved:
            active = decode(link, seq, amplitude)
            label = active[:alphabet].index(1)
            for i, bit in enumerate(active):
                if bit:
                    assert out[i] is None
                    out[i] = label
        assert tuple(out) == tuple(word)


def golden_clock(bounds):
    """Price the layer gaps with trace(H^k)-1 as an integral lower bound for lambda^k."""
    previous = 1
    row = (1, 0)
    rows = []
    for bound in bounds:
        threshold = 1 + 256 * previous * bound
        trace_previous, trace = 2, 3
        steps = 1
        while trace - 1 < threshold:
            trace_previous, trace = trace, 3 * trace - trace_previous
            steps += 1
        for _ in range(steps):
            x, y = row
            row = (2 * x + y, x + y)
        rows.append(row)
        previous = bound
    return rows


def check_golden_digits(digits, bounds):
    rows = golden_clock(bounds)
    residual = sum(x * p + y * z for (x, y), (p, z) in zip(rows, digits))
    recovered = []
    for (x, y), limit in zip(reversed(rows), reversed(bounds)):
        # For fixed z, the nearest first coordinate is rounded and clipped to the box.
        candidates = []
        for z in range(-limit, limit + 1):
            p = (2 * (residual - y * z) + x) // (2 * x)
            p = min(limit, max(-limit, p))
            candidates.append((abs(residual - x * p - y * z), p, z))
        _, p, z = min(candidates)
        recovered.append((p, z))
        residual -= x * p + y * z
    assert residual == 0 and recovered[::-1] == list(digits)


def main():
    rng = Random(202612121)
    count = 0
    for length in range(1, 7):
        for word in product(range(3), repeat=length):
            for noise in (0, 1, 4):
                verify(word, 3, noise, rng)
                count += 1
    matching_count = 0
    for width in range(1, 8):
        prefix = tuple(range(width))
        for matching in permutations(prefix):
            verify(prefix + matching, width, 2, rng)
            matching_count += 1
    for _ in range(64):
        verify(tuple(rng.randrange(18) for _ in range(96)), 18, 7, rng)
        count += 1
    print(f"{count} winding words and {matching_count} header-identified knot matchings verified")
    small_box = tuple(product(range(-1, 2), repeat=2))
    golden = 0
    for digits in product(small_box, repeat=3):
        check_golden_digits(digits, [1, 1, 1])
        golden += 1
    for _ in range(160):
        bounds = [rng.choice((1, 1, 2, 5, 64, 256)) for _ in range(rng.randrange(2, 25))]
        digits = [(rng.randint(-d, d), rng.randint(-d, d)) for d in bounds]
        check_golden_digits(digits, bounds)
        golden += 1
    print(f"{golden} two-coordinate arrays recovered by the golden-ratio torus clock")


if __name__ == "__main__":
    main()
