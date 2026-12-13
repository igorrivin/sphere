"""Add the PR 12 nonplanar eight-tetrahedron sphere to the rooted core inventory."""

from argparse import ArgumentParser
from fractions import Fraction

from verify_cyclic_word_primitive_rate import run


SIGNATURE = "iLvAQPcbeffgghhhaaaaaaaaa"
PROFILE = (8, 0, 0, 16, 0, 0, 0, 0, 8)
FLAGS = 32


def check_profile():
    from regina import engine as regina

    sphere = regina.Triangulation3.fromIsoSig(SIGNATURE)
    if not sphere.isValid() or not sphere.isClosed() or not sphere.isSphere():
        raise ValueError("The signature must give a closed triangulated sphere")
    corners = [len({tet.vertex(i).index() for i in range(4)}) for tet in sphere.tetrahedra()]
    links = [v.degree() for v in sphere.vertices()]
    rims = {tuple(sorted(f.edge(i).index() for i in range(3))) for f in sphere.triangles()}
    pairs = {
        tuple(sorted((t.index(), t.adjacentTetrahedron(i).index())))
        for t in sphere.tetrahedra() for i in range(4)
    }
    order = len(sphere.findAllIsomorphisms(sphere))
    if (corners, links, len(rims), len(pairs), order) != ([4] * 8, [8] * 4, 16, 13, 6):
        raise ValueError("Unexpected physical profile of the eight-tetrahedron sphere")
    if 24 * sphere.size() // order != FLAGS:
        raise ValueError("Incorrect number of rooted flags")
    print(f"{SIGNATURE} has {FLAGS} flags and {len(rims)} distinct embedded face rims")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--check-core", action="store_true", help="also regenerate the profile in Regina")
    args = parser.parse_args()
    if args.check_core:
        check_profile()
    run(Fraction("10.72"), Fraction("10.927"), added_profiles={PROFILE: FLAGS})
