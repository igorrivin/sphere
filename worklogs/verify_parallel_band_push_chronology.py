"""Check the signed band actions and the Seifert zero-pattern inverse over Z."""

from itertools import permutations, product
from math import factorial


def require(condition):
    if not condition:
        raise ValueError("band action or chronology disagrees")


def matchings(slots):
    if not slots:
        yield ()
        return
    first, *remaining = slots
    for j, end in enumerate(remaining):
        for tail in matchings(remaining[:j] + remaining[j + 1:]):
            yield ((first, end),) + tail


def intersections(chords):
    def signed(i, j):
        a, b = chords[i]
        c, d = chords[j]
        return int(a < c < b < d) - int(c < a < d < b)
    return [[signed(i, j) for j in range(len(chords))] for i in range(len(chords))]


def doubled_form(chords):
    doubled = []
    for a, b in chords:
        doubled.extend(((2*a, 2*b+1), (2*a+1, 2*b)))
    return intersections(doubled)


def variation(initial, chronological, form):
    pairings = list(initial)
    difference = [0]*len(pairings)
    for core in chronological:
        change = pairings[core] if core % 2 == 0 else -pairings[core]
        difference[core] += change
        pairings = [p+change*k for p, k in zip(pairings, form[core])]
    return difference


def check_order(form, order):
    rank = len(form)
    chronological = [2*j+r for j in order for r in (0, 1)]
    places = {core: position for position, core in enumerate(chronological)}
    # Independently multiply all absolute transvections on every input basis vector.
    for row in form:
        predicted = [row[j] if j % 2 == 0 else -row[j] for j in range(rank)]
        require(variation(row, chronological, form) == predicted)
        require(all(sum(predicted[i]*form[i][j] for i in range(rank)) == 0
                    for j in range(rank)))
    # The signed triangular matrix should invert the relative variation map.
    inverse = [[(1 if j % 2 == 0 else -1) if i == j else
                (-form[i][j] if places[i] < places[j] else 0)
                for i in range(rank)] for j in range(rank)]
    for column in range(rank):
        basis = [int(i == column) for i in range(rank)]
        z = variation(basis, chronological, form)
        require([sum(a*b for a, b in zip(row, z)) for row in inverse] == basis)
    return inverse


def check_clock(p, q):
    signatures = set()
    for data_matching in permutations(range(p)):
        clocks = [(i, q+p+i) for i in range(q)]
        data = [(q+i, 2*q+p+j) for i, j in enumerate(data_matching)]
        form = doubled_form(clocks + data)
        for clock_order in permutations(range(q)):
            for gaps in product(range(q+1), repeat=p):
                order = []
                for gap in range(q+1):
                    order.extend(q+i for i, choice in enumerate(gaps) if choice == gap)
                    if gap < q:
                        order.append(clock_order[gap])
                seifert = check_order(form, order)
                clock_rank = [sum(seifert[2*i][2*j] != 0 for j in range(q) if i != j)
                              for i in range(q)]
                data_gap = tuple(sum(seifert[2*(q+i)][2*j] != 0 for j in range(q))
                                 for i in range(p))
                require(tuple(sorted(range(q), key=clock_rank.__getitem__)) == clock_order)
                require(data_gap == gaps)
                signatures.add((data_matching, tuple(clock_rank), data_gap))
    require(len(signatures) == factorial(p)*factorial(q)*(q+1)**p)
    return len(signatures)


if __name__ == "__main__":
    total = 0
    for chords in matchings(list(range(8))):
        form = doubled_form(chords)
        for order in permutations(range(4)):
            check_order(form, order)
            total += 1
    print(f"{total} four-pair diagrams with orders verified")
    print(f"{check_clock(3, 2)} independent matching and chronology records recovered")
