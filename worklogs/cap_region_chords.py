"""Compute cap lengths and bank regions from the cyclic positions of the jobs."""

from dataclasses import dataclass


@dataclass(frozen=True)
class Band:
    first: int
    second: int
    first_bank: int | None = None
    second_bank: int | None = None


class Components:
    def __init__(self, size):
        self.parents = list(range(size))
        self.count = size

    def root(self, item):
        while self.parents[item] != item:
            self.parents[item] = self.parents[self.parents[item]]
            item = self.parents[item]
        return item

    def join(self, first, second):
        a, b = self.root(first), self.root(second)
        if a == b:
            return False
        self.parents[a] = b
        self.count -= 1
        return True


def construct_bands(matching, order):
    """Use slots i and n + matching[i], with both blocks in their numerical order."""
    n = len(matching)
    assert sorted(matching) == sorted(order) == list(range(n))
    bands = []
    lengths = [0] * n
    for job in order:
        source, target = job, n + matching[job]
        updated = []
        length = 3
        for band in bands:
            first_inside = source < band.first < target
            second_inside = source < band.second < target
            if first_inside == second_inside:
                updated.append(band)
                continue
            first_bank = 2 * job + int(first_inside)
            second_bank = 2 * job + int(second_inside)
            updated.append(Band(band.first, target, band.first_bank, first_bank))
            updated.append(Band(target, band.second, second_bank, band.second_bank))
            length += 4
        updated.append(Band(source, target))
        bands = updated
        lengths[job] = length
    return bands, lengths


def region_cost(matching, order):
    bands, lengths = construct_bands(matching, order)
    regions = Components(2 * len(matching))
    for band in bands:
        if band.first_bank is not None and band.second_bank is not None:
            regions.join(band.first_bank, band.second_bank)
    region_count = regions.count
    feedback = []
    for i in sorted(range(len(matching)), key=lengths.__getitem__, reverse=True):
        if not regions.join(2 * i, 2 * i + 1):
            feedback.append(i)
    return (tuple(lengths[i] for i in order), region_count, regions.count,
            sum(lengths[i] for i in feedback))
