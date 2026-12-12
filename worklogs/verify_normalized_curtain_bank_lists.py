"""Compare each normalized rank cut with two independently assembled lists of banks."""

from itertools import pairwise

from verify_renewable_outer_pole_disk import mate, shift
from verify_staggered_two_lane_book import NamedBall, R, join
from verify_two_ended_socket_curtain import face


def make_list(lengths):
    tri = R.Triangulation3()
    pages = {}
    right_end = []
    left = 0
    for length in lengths:
        right = left + length
        template = NamedBall([(q, 'C', a, b) for q in ('A', 'V')
                              for a, b in pairwise(range(left, right + 1))])
        template.layer(('A', 'C', 'T', left), [('A', 'C', left)])
        template.layer(('A', 'C', 'T', right), ['ACT', ('A', 'C', right)])
        offset = tri.size()
        tri.insertTriangulation(template.tri)

        def location(names, exterior=False, template=template, offset=offset):
            return shift(face(template, names, exterior), offset)

        left_end = [location((*edge, left), True) for edge in ('AT', 'TC', 'CV')]
        if right_end:
            for (i, j, names), (k, l, roles) in zip(right_end, left_end):
                join((tri.tetrahedron(i), names, j), (tri.tetrahedron(k), roles, l))
            pages[left] = (False, left_end)
        right_end = [location((*edge, right), True) for edge in ('AT', 'TC', 'CV')]
        curtain = location('ACT')
        for w in range(left + 1, right):
            pages[w] = (True, [curtain, location(('A', 'C', w)), location(('V', 'C', w))])
        left = right
    assert tri.isValid() and tri.isBall()
    return tri, pages


def split_lengths(lengths, cut):
    first, second = [], []
    for n in lengths:
        before = min(cut, n)
        if before:
            first.append(before)
        if n > before:
            second.append(n - before)
        cut -= before
    return first, second


def compare(lengths):
    tri, pages = make_list(lengths)
    for w, (interior, page) in pages.items():
        cut = R.Triangulation3(tri)
        occurrences = [(ref, mate(tri, ref)) for ref in page]
        for i, j, _ in page:
            cut.tetrahedron(i).unjoin(j)
        assert cut.countComponents() == 2
        if interior:
            for component in (0, 1):
                cell = ('A', 'C', 'T', w)
                new = cut.newTetrahedron()
                for options, target in zip(occurrences[:2], (w, 'T')):
                    ((i, j, roles),) = [ref for ref in options
                                        if cut.tetrahedron(ref[0]).component().index() == component]
                    join((cut.tetrahedron(i), roles, j), (new, cell, cell.index(target)))
        actual = cut.triangulateComponents()
        assert all(ball.isBall() for ball in actual)
        expected = [make_list(part)[0].isoSig() for part in split_lengths(lengths, w)]
        assert sorted(ball.isoSig() for ball in actual) == sorted(expected)
    return len(pages)


if __name__ == '__main__':
    fixtures = [(3,), (2, 5), (3, 1, 4, 2), (1, 3, 2, 1, 5, 1), (1,) * 11]
    print(f'{sum(map(compare, fixtures))} cuts of up to 11-bank lists give both predicted ball signatures.')
