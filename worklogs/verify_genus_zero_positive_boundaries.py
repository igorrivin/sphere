"""Compare the unmarked outer boundaries of the genus-zero two-packet inputs."""
from collections import Counter
from itertools import permutations

from verify_unfolded_station_links import assemble_unfolded, make_packet


def signature_counts(rank):
    packet = make_packet(refill=True)
    signatures = Counter()
    sizes = set()
    for odd in permutations(range(1, 2*rank+1, 2)):
        even = tuple(i+1 for i in reversed(odd))
        t, _ = assemble_unfolded(odd + even, packet)
        assert t.isValid() and not t.isIdeal() and t.countBoundaryComponents() == 1
        surface = t.boundaryComponent(0).build()
        assert surface.isValid() and surface.isOrientable() and surface.eulerChar() == 2-2*rank
        signatures[surface.isoSig()] += 1
        sizes.add(surface.size())
    return signatures, sizes


if __name__ == "__main__":
    counts, sizes = signature_counts(4)
    assert len(counts) == 24 and set(counts.values()) == {1} and sizes == {194}
    print("24 genus-zero inputs, 24 distinct unmarked positive boundaries, 194 triangles each.")
