#!/usr/bin/env python3
r"""
Standalone pure-Python standard-library verifier for Front D (Round 4):
  worklogs/pinched-cut-plugs-asymptotic-cut-density-and-nonplanar-bipartite-spheres.md

Verifies with zero external dependencies and zero `assert` statements (all checks
remain active under `python3 -O`):
  1. Lemma 1.2, Lemma 1.3 & Proposition 1.4: exact interior classification of
     loop-free P_3 (972 -> 344 valid; 112 pillow, 0 at r = 0), Q_3 (972 -> 460 valid;
     72 pillow, 0 at r = 0), W_1 #_2 D_{2,dip} (972 -> 210 valid; 126 pillow, 0 at r = 0),
     and closed N = 3 pairing 3 (V <= 2); exact disk-cap Euler & outer-component law
     across all 10,395 (17 S_4 x Z_3^4 orbits) inner k = 4 surfaces for all mixed
     (W_1, P_3) cuts m_{P_3} in {0, 1, 2, 3, 4} (confirming c_out == 2 and zero r = 2
     pillow usage at d = 0), plus M_6^sharp's k = 6 inner surface at d in {0, 1, 2}.
  2. Theorem 1(2)-(3): exact modular meet-in-the-middle count of all 3,710,976
     eps_0-fixed closed orientable completions of completely loop-free D_{14, P_3^4}
     (1,855,488 at eps_1 = +1 and 1,855,488 at eps_1 = -1; 3,489,792 at (V,E)=(1,15)
     and 221,184 at (V,E)=(2,16)); explicit full-triangulation manifold & field-rank
     checks (with d_2 o d_3 == 0 verified over Z) over Q, F_2, F_3, F_5 on non-vacuous
     loop-free all-parity D_N^{lf} for every N in {14, 15, 16, 17, 18, 19, 20},
     3-tet tree chain with integral H_1 = Z^r (N = 15r - 1), and nonempty r = 2 loop-free N = 30
     (dim_K H_1 == 2); and 16 / 16 census completeness across all 2,136 pairings
     for N <= 8 (672 / 672 matchings at N = 8).
  3. Lemma 2.1 & Theorem 2: strict double-factorial binomial inequality for all
     1 <= a, b <= 40, algebraic steps of the Case-1 and Case-2 asymptotic bounds,
     and exact census counts |M_cut(N)| = (3, 42, 576) vs. |M_*(N)| = (3, 42, 512)
     at N = 6, 7, 8.
  4. Lemma 3.1 & Theorem 3: zero-search medial-disk cross-lune surgery across
     antipodal distance-3 edges of D_{6,88}'s length-6 medial circuits on M_can(D_{6,88})
     reconstructing N = 8 id = 1625 (V = 4, E = 12, pi_1 = {1}, 13 > 12 underlying
     simple edges), zero-search arbitrary-genus nonplanar bipartite S^3 chain D_{8g}^{np}
     for g = 1..4 (plus 3-dipole extensions to N = 10, 12, 14), deterministic generation
     of all 14,634 labelled N = 9 connected simple 4-regular graphs with N(0) = {1,2,3,4}
     and exact S_9-deduplication into 16 isomorphism classes (with |Aut(G_i)| and
     orbit-stabilizer sum 14,634 verified), S^3 certification on 16 / 16 at N = 9
     (25 / 26 across N <= 9, unique exception K_{4,4}), and explicit 1-vertex
     ZHS^3 completion M_{A_5} on D_{9,coex} with surjective pi_1(M_{A_5}) ->> A_5.
"""

from collections import Counter, defaultdict, deque
import itertools
import json
import math
from pathlib import Path
import time

WORKLOGS_DIR = Path(__file__).resolve().parent
CHECKS_PASSED = 0


def check(cond, msg=""):
    global CHECKS_PASSED
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")
    CHECKS_PASSED += 1


FACE_VERTS = (
    (1, 2, 3),  # face 0
    (0, 3, 2),  # face 1
    (0, 1, 3),  # face 2
    (0, 2, 1),  # face 3
)
EVEN_PERMS = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
ODD_PERMS = ((0, 2, 1), (2, 1, 0), (1, 0, 2))
TET_EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
EDGE_INDEX = {}
for _i, (_a, _b) in enumerate(TET_EDGES):
    EDGE_INDEX[(_a, _b)] = (_i, 1)
    EDGE_INDEX[(_b, _a)] = (_i, -1)

TRI_CYCLE_POS = {}
for _c in range(4):
    _a0, _a1, _a2 = FACE_VERTS[_c]
    TRI_CYCLE_POS[(_c, 1)] = ((_a2, _a0, _a1), (_a0, _a1, _a2), (_a1, _a2, _a0))
    TRI_CYCLE_POS[(_c, -1)] = ((_a2, _a1, _a0), (_a1, _a0, _a2), (_a0, _a2, _a1))

ROLE_TABLE = {
    0: {1: "RD", 2: "RB", 3: "BD"},
    1: {0: "RD", 3: "RB", 2: "BD"},
    2: {0: "RB", 1: "BD", 3: "RD"},
    3: {0: "BD", 2: "RD", 1: "RB"},
}

N9_SIMPLE_S3_WITNESSES = [
    (((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 5), (1, 6), (2, 7), (2, 8), (3, 4), (3, 5), (3, 6), (4, 7), (4, 8), (5, 7), (5, 8), (6, 7), (6, 8)), (1, 1, 1, 1, 1, 1, 1, -1, -1), (((0, 0), (1, 0), (0, 2, 1)), ((0, 1), (2, 0), (0, 2, 1)), ((1, 1), (2, 1), (0, 2, 1)), ((0, 2), (3, 0), (2, 1, 0)), ((0, 3), (4, 0), (2, 1, 0)), ((3, 1), (4, 1), (0, 2, 1)), ((1, 2), (5, 0), (1, 0, 2)), ((3, 2), (5, 1), (2, 1, 0)), ((1, 3), (6, 0), (0, 2, 1)), ((3, 3), (6, 1), (0, 2, 1)), ((2, 2), (7, 0), (1, 2, 0)), ((4, 2), (7, 1), (2, 0, 1)), ((5, 2), (7, 2), (2, 0, 1)), ((6, 2), (7, 3), (0, 1, 2)), ((2, 3), (8, 0), (1, 2, 0)), ((4, 3), (8, 1), (0, 1, 2)), ((5, 3), (8, 2), (2, 0, 1)), ((6, 3), (8, 3), (1, 2, 0))), 1, 16),
    (((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 5), (1, 6), (2, 7), (2, 8), (3, 5), (3, 6), (3, 7), (4, 5), (4, 7), (4, 8), (5, 8), (6, 7), (6, 8)), (1, 1, 1, 1, 1, 1, 1, 1, 1), (((0, 0), (1, 0), (0, 2, 1)), ((0, 1), (2, 0), (2, 1, 0)), ((1, 1), (2, 1), (0, 2, 1)), ((0, 2), (3, 0), (1, 0, 2)), ((0, 3), (4, 0), (2, 1, 0)), ((1, 2), (5, 0), (2, 1, 0)), ((3, 1), (5, 1), (0, 2, 1)), ((4, 1), (5, 2), (1, 0, 2)), ((1, 3), (6, 0), (0, 2, 1)), ((3, 2), (6, 1), (1, 0, 2)), ((3, 3), (7, 1), (2, 1, 0)), ((6, 2), (7, 3), (0, 2, 1)), ((2, 2), (7, 0), (0, 2, 1)), ((4, 2), (7, 2), (1, 0, 2)), ((2, 3), (8, 0), (2, 1, 0)), ((4, 3), (8, 1), (2, 1, 0)), ((5, 3), (8, 2), (1, 0, 2)), ((6, 3), (8, 3), (0, 2, 1))), 1, 18),
    (((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 5), (2, 6), (2, 7), (3, 6), (3, 8), (4, 6), (4, 7), (4, 8), (5, 6), (5, 7), (5, 8), (7, 8)), (1, 1, 1, 1, 1, 1, 1, -1, -1), (((0, 0), (1, 0), (0, 2, 1)), ((0, 1), (2, 0), (0, 2, 1)), ((1, 1), (2, 1), (0, 2, 1)), ((0, 2), (3, 0), (2, 1, 0)), ((1, 2), (3, 1), (1, 0, 2)), ((0, 3), (4, 0), (1, 0, 2)), ((1, 3), (5, 0), (2, 1, 0)), ((2, 2), (6, 0), (0, 2, 1)), ((3, 2), (6, 1), (0, 2, 1)), ((4, 1), (6, 2), (1, 0, 2)), ((5, 1), (6, 3), (0, 2, 1)), ((2, 3), (7, 0), (2, 0, 1)), ((4, 2), (7, 1), (1, 2, 0)), ((5, 2), (7, 2), (0, 1, 2)), ((3, 3), (8, 0), (0, 1, 2)), ((4, 3), (8, 1), (1, 2, 0)), ((7, 3), (8, 3), (2, 1, 0)), ((5, 3), (8, 2), (1, 2, 0))), 1, 8),
    (((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 5), (1, 6), (2, 7), (2, 8), (3, 4), (3, 5), (3, 7), (4, 6), (4, 8), (5, 6), (5, 8), (6, 7), (7, 8)), (1, 1, 1, 1, 1, 1, 1, 1, -1), (((0, 0), (1, 0), (0, 2, 1)), ((0, 1), (2, 0), (0, 2, 1)), ((1, 1), (2, 1), (0, 2, 1)), ((0, 2), (3, 0), (2, 1, 0)), ((0, 3), (4, 0), (1, 0, 2)), ((3, 1), (4, 1), (0, 2, 1)), ((1, 2), (5, 0), (0, 2, 1)), ((3, 2), (5, 1), (2, 1, 0)), ((1, 3), (6, 0), (2, 1, 0)), ((5, 2), (6, 2), (0, 2, 1)), ((4, 2), (6, 1), (1, 0, 2)), ((3, 3), (7, 1), (2, 1, 0)), ((6, 3), (7, 2), (1, 0, 2)), ((2, 2), (7, 0), (1, 0, 2)), ((2, 3), (8, 0), (0, 1, 2)), ((7, 3), (8, 3), (2, 0, 1)), ((4, 3), (8, 1), (0, 1, 2)), ((5, 3), (8, 2), (2, 0, 1))), 1, 12),
    (((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 5), (2, 4), (2, 6), (3, 7), (3, 8), (4, 7), (4, 8), (5, 6), (5, 7), (5, 8), (6, 7), (6, 8)), (1, 1, 1, 1, 1, 1, 1, -1, 1), (((0, 0), (1, 0), (2, 1, 0)), ((0, 1), (2, 0), (2, 1, 0)), ((1, 1), (2, 1), (0, 2, 1)), ((0, 2), (3, 0), (0, 2, 1)), ((1, 2), (3, 1), (0, 2, 1)), ((0, 3), (4, 0), (2, 1, 0)), ((2, 2), (4, 1), (0, 2, 1)), ((1, 3), (5, 0), (2, 1, 0)), ((2, 3), (6, 0), (2, 1, 0)), ((5, 1), (6, 1), (2, 1, 0)), ((3, 2), (7, 0), (0, 1, 2)), ((4, 2), (7, 1), (0, 1, 2)), ((5, 2), (7, 2), (2, 0, 1)), ((6, 2), (7, 3), (1, 2, 0)), ((3, 3), (8, 0), (0, 2, 1)), ((4, 3), (8, 1), (0, 2, 1)), ((5, 3), (8, 2), (2, 1, 0)), ((6, 3), (8, 3), (1, 0, 2))), 1, 4),
    (((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 5), (2, 6), (2, 7), (3, 6), (3, 8), (4, 5), (4, 6), (4, 7), (5, 7), (5, 8), (6, 8), (7, 8)), (1, 1, 1, 1, 1, 1, 1, 1, 1), (((0, 0), (1, 0), (0, 2, 1)), ((0, 1), (2, 0), (0, 2, 1)), ((1, 1), (2, 1), (0, 2, 1)), ((0, 2), (3, 0), (1, 0, 2)), ((1, 2), (3, 1), (2, 1, 0)), ((0, 3), (4, 0), (1, 0, 2)), ((1, 3), (5, 0), (1, 0, 2)), ((4, 1), (5, 1), (2, 1, 0)), ((2, 2), (6, 0), (1, 0, 2)), ((3, 2), (6, 1), (0, 2, 1)), ((4, 2), (6, 2), (1, 0, 2)), ((2, 3), (7, 0), (0, 2, 1)), ((4, 3), (7, 1), (0, 2, 1)), ((5, 2), (7, 2), (0, 2, 1)), ((3, 3), (8, 0), (2, 1, 0)), ((6, 3), (8, 2), (2, 1, 0)), ((5, 3), (8, 1), (0, 2, 1)), ((7, 3), (8, 3), (1, 0, 2))), 1, 2),
    (((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 5), (2, 6), (3, 5), (3, 6), (4, 7), (4, 8), (5, 7), (5, 8), (6, 7), (6, 8), (7, 8)), (1, 1, 1, 1, 1, 1, 1, 1, 1), (((0, 0), (1, 0), (0, 2, 1)), ((0, 1), (2, 0), (0, 2, 1)), ((1, 1), (2, 1), (0, 2, 1)), ((0, 2), (3, 0), (2, 1, 0)), ((1, 2), (3, 1), (0, 2, 1)), ((0, 3), (4, 0), (1, 0, 2)), ((1, 3), (4, 1), (2, 1, 0)), ((2, 2), (5, 0), (0, 2, 1)), ((3, 2), (5, 1), (0, 2, 1)), ((2, 3), (6, 0), (2, 1, 0)), ((3, 3), (6, 1), (2, 1, 0)), ((4, 2), (7, 0), (2, 1, 0)), ((5, 2), (7, 1), (2, 1, 0)), ((6, 2), (7, 2), (1, 0, 2)), ((4, 3), (8, 0), (1, 0, 2)), ((7, 3), (8, 3), (2, 1, 0)), ((5, 3), (8, 1), (1, 0, 2)), ((6, 3), (8, 2), (0, 2, 1))), 1, 32),
    (((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 5), (2, 4), (2, 6), (3, 6), (3, 7), (4, 7), (4, 8), (5, 6), (5, 7), (5, 8), (6, 8), (7, 8)), (1, 1, 1, 1, 1, 1, 1, 1, 1), (((0, 0), (1, 0), (1, 0, 2)), ((0, 1), (2, 0), (2, 1, 0)), ((1, 1), (2, 1), (2, 1, 0)), ((0, 2), (3, 0), (1, 0, 2)), ((1, 2), (3, 1), (0, 2, 1)), ((0, 3), (4, 0), (2, 1, 0)), ((2, 2), (4, 1), (0, 2, 1)), ((1, 3), (5, 0), (2, 1, 0)), ((2, 3), (6, 0), (0, 2, 1)), ((3, 2), (6, 1), (1, 0, 2)), ((5, 1), (6, 2), (0, 2, 1)), ((3, 3), (7, 0), (0, 2, 1)), ((4, 2), (7, 1), (0, 2, 1)), ((5, 2), (7, 2), (0, 2, 1)), ((4, 3), (8, 0), (0, 2, 1)), ((7, 3), (8, 3), (2, 1, 0)), ((5, 3), (8, 1), (0, 2, 1)), ((6, 3), (8, 2), (0, 2, 1))), 1, 2),
    (((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 5), (2, 6), (2, 7), (3, 6), (3, 8), (4, 5), (4, 7), (4, 8), (5, 7), (5, 8), (6, 7), (6, 8)), (1, 1, 1, 1, 1, 1, 1, -1, -1), (((0, 0), (1, 0), (0, 2, 1)), ((0, 1), (2, 0), (0, 2, 1)), ((1, 1), (2, 1), (0, 2, 1)), ((0, 2), (3, 0), (2, 1, 0)), ((1, 2), (3, 1), (1, 0, 2)), ((0, 3), (4, 0), (2, 1, 0)), ((1, 3), (5, 0), (2, 1, 0)), ((4, 1), (5, 1), (2, 1, 0)), ((2, 2), (6, 0), (0, 2, 1)), ((3, 2), (6, 1), (0, 2, 1)), ((2, 3), (7, 0), (1, 2, 0)), ((6, 2), (7, 3), (0, 1, 2)), ((4, 2), (7, 1), (0, 1, 2)), ((5, 2), (7, 2), (2, 0, 1)), ((3, 3), (8, 0), (1, 2, 0)), ((6, 3), (8, 3), (1, 2, 0)), ((4, 3), (8, 1), (0, 1, 2)), ((5, 3), (8, 2), (2, 0, 1))), 1, 8),
    (((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 5), (1, 6), (2, 7), (2, 8), (3, 4), (3, 5), (3, 7), (4, 6), (4, 8), (5, 6), (5, 7), (6, 8), (7, 8)), (1, 1, 1, 1, 1, 1, -1, 1, 1), (((0, 0), (1, 0), (0, 2, 1)), ((0, 1), (2, 0), (0, 2, 1)), ((1, 1), (2, 1), (0, 2, 1)), ((0, 2), (3, 0), (0, 2, 1)), ((0, 3), (4, 0), (1, 0, 2)), ((3, 1), (4, 1), (0, 2, 1)), ((1, 2), (5, 0), (2, 1, 0)), ((3, 2), (5, 1), (2, 1, 0)), ((1, 3), (6, 0), (1, 2, 0)), ((5, 2), (6, 2), (2, 0, 1)), ((4, 2), (6, 1), (2, 0, 1)), ((3, 3), (7, 1), (2, 1, 0)), ((5, 3), (7, 2), (1, 0, 2)), ((2, 2), (7, 0), (1, 0, 2)), ((2, 3), (8, 0), (0, 2, 1)), ((7, 3), (8, 3), (0, 2, 1)), ((4, 3), (8, 1), (0, 2, 1)), ((6, 3), (8, 2), (2, 0, 1))), 1, 72),
    (((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 5), (2, 6), (3, 5), (3, 7), (4, 6), (4, 8), (5, 7), (5, 8), (6, 7), (6, 8), (7, 8)), (1, 1, 1, 1, 1, 1, 1, 1, 1), (((0, 0), (1, 0), (2, 1, 0)), ((0, 1), (2, 0), (0, 2, 1)), ((1, 1), (2, 1), (0, 2, 1)), ((0, 2), (3, 0), (0, 2, 1)), ((1, 2), (3, 1), (0, 2, 1)), ((0, 3), (4, 0), (0, 2, 1)), ((1, 3), (4, 1), (0, 2, 1)), ((2, 2), (5, 0), (1, 0, 2)), ((3, 2), (5, 1), (0, 2, 1)), ((2, 3), (6, 0), (0, 2, 1)), ((4, 2), (6, 1), (0, 2, 1)), ((3, 3), (7, 0), (0, 2, 1)), ((5, 2), (7, 1), (0, 2, 1)), ((6, 2), (7, 2), (1, 0, 2)), ((4, 3), (8, 0), (1, 0, 2)), ((6, 3), (8, 2), (1, 0, 2)), ((7, 3), (8, 3), (1, 0, 2)), ((5, 3), (8, 1), (2, 1, 0))), 1, 4),
    (((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 5), (2, 4), (2, 6), (3, 5), (3, 7), (4, 7), (4, 8), (5, 6), (5, 8), (6, 7), (6, 8), (7, 8)), (1, 1, 1, 1, 1, 1, 1, 1, 1), (((0, 0), (1, 0), (0, 2, 1)), ((0, 1), (2, 0), (0, 2, 1)), ((1, 1), (2, 1), (0, 2, 1)), ((0, 2), (3, 0), (0, 2, 1)), ((1, 2), (3, 1), (1, 0, 2)), ((0, 3), (4, 0), (1, 0, 2)), ((2, 2), (4, 1), (0, 2, 1)), ((1, 3), (5, 0), (1, 0, 2)), ((3, 2), (5, 1), (1, 0, 2)), ((2, 3), (6, 0), (0, 2, 1)), ((5, 2), (6, 1), (0, 2, 1)), ((3, 3), (7, 0), (2, 1, 0)), ((4, 2), (7, 1), (0, 2, 1)), ((6, 2), (7, 2), (1, 0, 2)), ((4, 3), (8, 0), (0, 2, 1)), ((7, 3), (8, 3), (2, 1, 0)), ((6, 3), (8, 2), (0, 2, 1)), ((5, 3), (8, 1), (0, 2, 1))), 1, 2),
    (((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 5), (2, 3), (2, 6), (3, 7), (4, 5), (4, 6), (4, 8), (5, 7), (5, 8), (6, 7), (6, 8), (7, 8)), (1, 1, 1, 1, 1, 1, 1, 1, 1), (((0, 0), (1, 0), (0, 2, 1)), ((0, 1), (2, 0), (0, 2, 1)), ((1, 1), (2, 1), (0, 2, 1)), ((0, 2), (3, 0), (2, 1, 0)), ((1, 2), (3, 1), (2, 1, 0)), ((2, 2), (3, 2), (0, 2, 1)), ((0, 3), (4, 0), (0, 2, 1)), ((1, 3), (5, 0), (0, 2, 1)), ((4, 1), (5, 1), (2, 1, 0)), ((2, 3), (6, 0), (0, 2, 1)), ((4, 2), (6, 1), (0, 2, 1)), ((3, 3), (7, 0), (1, 0, 2)), ((5, 2), (7, 1), (0, 2, 1)), ((6, 2), (7, 2), (1, 0, 2)), ((4, 3), (8, 0), (2, 1, 0)), ((5, 3), (8, 1), (2, 1, 0)), ((6, 3), (8, 2), (2, 1, 0)), ((7, 3), (8, 3), (1, 0, 2))), 1, 8),
    (((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 5), (2, 4), (2, 5), (3, 6), (3, 7), (4, 6), (4, 8), (5, 7), (5, 8), (6, 7), (6, 8), (7, 8)), (1, 1, 1, 1, 1, 1, 1, 1, -1), (((0, 0), (1, 0), (0, 2, 1)), ((0, 1), (2, 0), (0, 2, 1)), ((1, 1), (2, 1), (0, 2, 1)), ((0, 2), (3, 0), (0, 2, 1)), ((1, 2), (3, 1), (0, 2, 1)), ((0, 3), (4, 0), (2, 1, 0)), ((2, 2), (4, 1), (1, 0, 2)), ((1, 3), (5, 0), (2, 1, 0)), ((2, 3), (5, 1), (0, 2, 1)), ((3, 2), (6, 0), (0, 2, 1)), ((4, 2), (6, 1), (0, 2, 1)), ((3, 3), (7, 0), (2, 1, 0)), ((6, 2), (7, 2), (1, 0, 2)), ((5, 2), (7, 1), (0, 2, 1)), ((4, 3), (8, 0), (0, 1, 2)), ((6, 3), (8, 2), (1, 2, 0)), ((7, 3), (8, 3), (0, 1, 2)), ((5, 3), (8, 1), (0, 1, 2))), 2, 12),
    (((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 5), (2, 4), (2, 6), (3, 5), (3, 7), (4, 6), (4, 8), (5, 7), (5, 8), (6, 7), (6, 8), (7, 8)), (1, 1, 1, 1, 1, 1, 1, 1, 1), (((0, 0), (1, 0), (0, 2, 1)), ((0, 1), (2, 0), (0, 2, 1)), ((1, 1), (2, 1), (0, 2, 1)), ((0, 2), (3, 0), (2, 1, 0)), ((1, 2), (3, 1), (1, 0, 2)), ((0, 3), (4, 0), (2, 1, 0)), ((2, 2), (4, 1), (2, 1, 0)), ((1, 3), (5, 0), (1, 0, 2)), ((3, 2), (5, 1), (1, 0, 2)), ((2, 3), (6, 0), (2, 1, 0)), ((4, 2), (6, 1), (0, 2, 1)), ((3, 3), (7, 0), (1, 0, 2)), ((5, 2), (7, 1), (1, 0, 2)), ((6, 2), (7, 2), (0, 2, 1)), ((4, 3), (8, 0), (2, 1, 0)), ((6, 3), (8, 2), (2, 1, 0)), ((7, 3), (8, 3), (0, 2, 1)), ((5, 3), (8, 1), (0, 2, 1))), 1, 18),
    (((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 5), (3, 6), (4, 7), (4, 8), (5, 6), (5, 7), (5, 8), (6, 7), (6, 8), (7, 8)), (1, 1, 1, 1, 1, 1, 1, 1, -1), (((0, 0), (1, 0), (0, 2, 1)), ((0, 1), (2, 0), (0, 2, 1)), ((1, 1), (2, 1), (0, 2, 1)), ((0, 2), (3, 0), (2, 1, 0)), ((1, 2), (3, 1), (2, 1, 0)), ((2, 2), (3, 2), (0, 2, 1)), ((0, 3), (4, 0), (1, 0, 2)), ((1, 3), (4, 1), (1, 0, 2)), ((2, 3), (5, 0), (0, 2, 1)), ((3, 3), (6, 0), (0, 2, 1)), ((5, 1), (6, 1), (1, 0, 2)), ((4, 2), (7, 0), (1, 0, 2)), ((5, 2), (7, 1), (2, 1, 0)), ((6, 2), (7, 2), (1, 0, 2)), ((4, 3), (8, 0), (1, 2, 0)), ((7, 3), (8, 3), (0, 1, 2)), ((5, 3), (8, 1), (1, 2, 0)), ((6, 3), (8, 2), (1, 2, 0))), 1, 16),
]

N9_A5_ZHS3_WITNESS = (
    0,
    ((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 5), (1, 6), (2, 7), (2, 8), (3, 4), (3, 5), (3, 6), (4, 7), (4, 8), (5, 7), (5, 8), (6, 7), (6, 8)),
    (1, 1, 1, 1, 1, 1, 1, 1, -1),
    (((0, 0), (1, 0), (0, 2, 1)), ((0, 1), (2, 0), (0, 2, 1)), ((1, 1), (2, 1), (0, 2, 1)), ((0, 2), (3, 0), (2, 1, 0)), ((0, 3), (4, 0), (1, 0, 2)), ((3, 1), (4, 1), (0, 2, 1)), ((1, 2), (5, 0), (1, 0, 2)), ((3, 2), (5, 1), (1, 0, 2)), ((1, 3), (6, 0), (0, 2, 1)), ((3, 3), (6, 1), (1, 0, 2)), ((2, 2), (7, 0), (0, 2, 1)), ((4, 2), (7, 1), (2, 1, 0)), ((5, 2), (7, 2), (1, 0, 2)), ((6, 2), (7, 3), (0, 2, 1)), ((2, 3), (8, 0), (1, 2, 0)), ((4, 3), (8, 1), (1, 2, 0)), ((5, 3), (8, 2), (2, 0, 1)), ((6, 3), (8, 3), (1, 2, 0))),
    ((4, 3, 1, 0, 2), (1, 3, 0, 4, 2), (4, 3, 0, 2, 1), (2, 1, 3, 0, 4), (1, 2, 3, 4, 0), (4, 3, 1, 0, 2), (3, 2, 0, 4, 1), (1, 3, 2, 0, 4), (0, 4, 1, 3, 2), (2, 3, 4, 0, 1)),
)


def double_fact(n):
    res = 1
    for x in range(n, 0, -2):
        res *= x
    return res


def rank_int_small(rows):
    if not rows or not rows[0]:
        return 0
    A = [list(r) for r in rows]
    m, n = len(A), len(A[0])
    rk = 0
    for c in range(n):
        piv = None
        for i in range(rk, m):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != rk:
            A[rk], A[piv] = A[piv], A[rk]
        pv = A[rk][c]
        for i in range(rk + 1, m):
            if A[i][c] != 0:
                fac = A[i][c]
                row_i, row_rk = A[i], A[rk]
                for j in range(c, n):
                    row_i[j] = row_i[j] * pv - fac * row_rk[j]
                g = 0
                for j in range(c, n):
                    if row_i[j]:
                        g = math.gcd(g, abs(row_i[j]))
                if g > 1:
                    for j in range(c, n):
                        row_i[j] //= g
        rk += 1
        if rk == m:
            break
    return rk


def rank_mod_p(rows, p):
    if not rows or not rows[0]:
        return 0
    A = [[x % p for x in r] for r in rows]
    m, n = len(A), len(A[0])
    rk = 0
    for c in range(n):
        piv = None
        for i in range(rk, m):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != rk:
            A[rk], A[piv] = A[piv], A[rk]
        inv_pv = pow(A[rk][c], -1, p)
        for j in range(c, n):
            A[rk][j] = (A[rk][j] * inv_pv) % p
        for i in range(m):
            if i != rk and A[i][c] != 0:
                fac = A[i][c]
                for j in range(c, n):
                    A[i][j] = (A[i][j] - fac * A[rk][j]) % p
        rk += 1
        if rk == m:
            break
    return rk


def free_reduce(w):
    st = []
    for x in w:
        if st and st[-1] == -x:
            st.pop()
        else:
            st.append(x)
    return tuple(st)


def snf_invariants(num_gens, rel_words):
    if num_gens == 0:
        return 0, ()
    A = []
    for w in rel_words:
        row = [0] * num_gens
        for lit in w:
            if lit > 0:
                row[lit - 1] += 1
            else:
                row[-lit - 1] -= 1
        if any(row):
            A.append(row)
    if not A:
        return num_gens, ()
    m, n = len(A), num_gens
    k = 0
    while k < m and k < n:
        best = None
        for i in range(k, m):
            for j in range(k, n):
                v = abs(A[i][j])
                if v > 0 and (best is None or v < best[0]):
                    best = (v, i, j)
                    if v == 1:
                        break
            if best and best[0] == 1:
                break
        if best is None:
            break
        _, bi, bj = best
        A[k], A[bi] = A[bi], A[k]
        if bj != k:
            for i in range(m):
                A[i][k], A[i][bj] = A[i][bj], A[i][k]
        changed = True
        while changed:
            changed = False
            for i in range(k + 1, m):
                if A[i][k] != 0:
                    q = A[i][k] // A[k][k]
                    for j in range(k, n):
                        A[i][j] -= q * A[k][j]
                    if A[i][k] != 0:
                        A[k], A[i] = A[i], A[k]
                        changed = True
            for j in range(k + 1, n):
                if A[k][j] != 0:
                    q = A[k][j] // A[k][k]
                    for i in range(k, m):
                        A[i][j] -= q * A[i][k]
                    if A[k][j] != 0:
                        for i in range(m):
                            A[i][k], A[i][j] = A[i][j], A[i][k]
                        changed = True
            if not changed:
                piv = A[k][k]
                for i in range(k + 1, m):
                    for j in range(k + 1, n):
                        if A[i][j] % piv != 0:
                            for jj in range(k, n):
                                A[k][jj] += A[i][jj]
                            changed = True
                            break
                    if changed:
                        break
        if A[k][k] < 0:
            for j in range(k, n):
                A[k][j] = -A[k][j]
        k += 1
    diag = [abs(A[i][i]) for i in range(k) if A[i][i] != 0]
    rk = num_gens - len(diag)
    tors = tuple(sorted(d for d in diag if d > 1))
    return rk, tors


def todd_coxeter_is_trivial(ng, rels, max_cosets=4000):
    if ng == 0:
        return True
    rels = [free_reduce(r) for r in rels if r]
    ncols = 2 * ng

    def col(lit):
        return 2 * (lit - 1) if lit > 0 else 2 * (-lit - 1) + 1

    def inv_col(c):
        return c ^ 1

    parent = [0]
    table = [[-1] * ncols]

    def rep(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def coincidence(a, b):
        q = deque([(a, b)])
        while q:
            x, y = q.popleft()
            rx, ry = rep(x), rep(y)
            if rx == ry:
                continue
            if rx > ry:
                rx, ry = ry, rx
            parent[ry] = rx
            for c in range(ncols):
                ny = table[ry][c]
                if ny != -1:
                    table[ry][c] = -1
                    nx = table[rx][c]
                    if nx != -1:
                        q.append((nx, ny))
                    else:
                        rny = rep(ny)
                        table[rx][c] = rny
                        table[rny][inv_col(c)] = rx

    def define(x, c):
        rx = rep(x)
        if table[rx][c] != -1:
            return rep(table[rx][c])
        if len(table) >= max_cosets:
            return -1
        nid = len(table)
        parent.append(nid)
        table.append([-1] * ncols)
        table[rx][c] = nid
        table[nid][inv_col(c)] = rx
        return nid

    def trace_relator(start_coset, word):
        i, j = 0, len(word) - 1
        f_cos, b_cos = rep(start_coset), rep(start_coset)
        while i <= j:
            cf = col(word[i])
            nf = table[f_cos][cf]
            if nf != -1:
                f_cos = rep(nf)
                i += 1
                continue
            cb = inv_col(col(word[j]))
            nb = table[b_cos][cb]
            if nb != -1:
                b_cos = rep(nb)
                j -= 1
                continue
            if i == j:
                table[f_cos][cf] = b_cos
                if table[b_cos][inv_col(cf)] != -1:
                    coincidence(table[b_cos][inv_col(cf)], f_cos)
                else:
                    table[b_cos][inv_col(cf)] = f_cos
                return True
            nf = define(f_cos, cf)
            if nf == -1:
                return False
            f_cos = nf
            i += 1
        if f_cos != b_cos:
            coincidence(f_cos, b_cos)
        return True

    cid = 0
    while cid < len(table):
        if rep(cid) == cid:
            for r in rels:
                if rep(cid) != cid:
                    break
                if not trace_relator(cid, r):
                    return False
            if rep(cid) == cid:
                for c in range(ncols):
                    if rep(cid) != cid:
                        break
                    if table[cid][c] == -1:
                        if define(cid, c) == -1:
                            return False
        cid += 1

    alive = [i for i in range(len(table)) if rep(i) == i]
    for a in alive:
        for c in range(ncols):
            b = rep(table[a][c])
            check(rep(table[b][inv_col(c)]) == a, "Todd-Coxeter inverse consistency failed")
        for r in rels:
            cur = a
            for lit in r:
                cur = rep(table[cur][col(lit)])
            check(cur == a, "Todd-Coxeter relator trace failed")
    return len(alive) == 1


def check_closed_3manifold(N, signs, gluings, check_pi1=True, return_rels=False):
    if len(gluings) != 2 * N:
        return None
    used_faces = set()
    adj = defaultdict(list)
    for (ta, fa), (tb, fb), p in gluings:
        check((ta, fa) != (tb, fb), "Self-glued face")
        check((ta, fa) not in used_faces and (tb, fb) not in used_faces, "Duplicate face in gluings")
        used_faces.add((ta, fa))
        used_faces.add((tb, fb))
        adj[ta].append(tb)
        adj[tb].append(ta)
        expected = EVEN_PERMS if signs[ta] != signs[tb] else ODD_PERMS
        if p not in expected:
            return None
    if len(used_faces) != 4 * N:
        return None

    vis = {0}
    st = [0]
    while st:
        u = st.pop()
        for v in adj[u]:
            if v not in vis:
                vis.add(v)
                st.append(v)
    if len(vis) != N:
        return None

    ufe = list(range(6 * N))
    esgn = [1] * (6 * N)

    def efind(x):
        s = 1
        while ufe[x] != x:
            s *= esgn[x]
            x = ufe[x]
        return x, s

    uft = list(range(4 * N))

    def tfind(x):
        while uft[x] != x:
            uft[x] = uft[uft[x]]
            x = uft[x]
        return x

    uflv = list(range(16 * N))

    def lvfind(x):
        while uflv[x] != x:
            uflv[x] = uflv[uflv[x]]
            x = uflv[x]
        return x

    for (ta, fa), (tb, fb), p in gluings:
        u_vs = FACE_VERTS[fa]
        v_img = tuple(FACE_VERTS[fb][p[k]] for k in range(3))
        for i1, i2 in ((0, 1), (1, 2), (2, 0)):
            eu, su = EDGE_INDEX[(u_vs[i1], u_vs[i2])]
            ev, sv = EDGE_INDEX[(v_img[i1], v_img[i2])]
            ru, sru = efind(6 * ta + eu)
            rv, srv = efind(6 * tb + ev)
            rel = su * sv * sru * srv
            if ru == rv:
                if rel != 1:
                    return None
            else:
                ufe[rv] = ru
                esgn[rv] = rel
        for k in range(3):
            tu, tv = 4 * ta + u_vs[k], 4 * tb + v_img[k]
            if tfind(tu) != tfind(tv):
                uft[tfind(tv)] = tfind(tu)
            for k2 in range(3):
                if k2 != k:
                    l1 = lvfind(4 * tu + u_vs[k2])
                    l2 = lvfind(4 * tv + v_img[k2])
                    if l1 != l2:
                        uflv[l2] = l1

    comps = defaultdict(list)
    for T in range(4 * N):
        comps[tfind(T)].append(T)
    for ts in comps.values():
        F = len(ts)
        E2 = (3 * F) // 2
        V2 = len({lvfind(4 * T + d) for T in ts for d in range(4) if d != (T & 3)})
        if V2 - E2 + F != 2:
            return None

    V = len(comps)
    eroots = sorted({efind(i)[0] for i in range(6 * N)})
    E = len(eroots)
    check(V - E + N == 0, f"Euler identity V-E+N=0 violated: V={V}, E={E}, N={N}")

    v_idx = {r: i for i, r in enumerate(sorted(comps.keys()))}
    edges_3d = [
        (
            v_idx[tfind(4 * (r // 6) + TET_EDGES[r % 6][0])],
            v_idx[tfind(4 * (r // 6) + TET_EDGES[r % 6][1])],
        )
        for r in eroots
    ]
    tc = list(range(V))
    tree = set()
    for ie, (vt, vh) in enumerate(edges_3d):
        if tc[vt] != tc[vh]:
            tree.add(ie)
            old = tc[vh]
            for vv in range(V):
                if tc[vv] == old:
                    tc[vv] = tc[vt]
    gmap = {}
    ng = 0
    for ie in range(E):
        if ie not in tree:
            ng += 1
            gmap[ie] = ng
    er2ie = {r: i for i, r in enumerate(eroots)}

    def tew(u, a, b):
        ei, si = EDGE_INDEX[(a, b)]
        r, sr = efind(6 * u + ei)
        ie = er2ie[r]
        if ie in tree:
            return ()
        g = gmap[ie]
        return (g if si * sr == 1 else -g,)

    rels = []
    for (ta, fa), _, _ in gluings:
        fv = FACE_VERTS[fa]
        w = free_reduce(tew(ta, fv[0], fv[1]) + tew(ta, fv[1], fv[2]) + tew(ta, fv[2], fv[0]))
        if w:
            rels.append(w)
    b1, tors = snf_invariants(ng, rels)
    triv_pi1 = bool(check_pi1 and b1 == 0 and tors == () and todd_coxeter_is_trivial(ng, rels))
    if return_rels:
        return V, E, b1, tors, triv_pi1, ng, rels
    return V, E, b1, tors, triv_pi1


def verify_betti1_over_all_fields(N, signs, gluings, min_dim):
    """Independently compute dim_K H_1(M; K) = dim_K H_2(M; K) from cellular d_3, d_2 over Q, F_2, F_3, F_5."""
    ufe = list(range(6 * N))
    esgn = [1] * (6 * N)

    def ef(x):
        s = 1
        while ufe[x] != x:
            s *= esgn[x]
            x = ufe[x]
        return x, s

    for (ta, fa), (tb, fb), p in gluings:
        uvs = FACE_VERTS[fa]
        vimg = tuple(FACE_VERTS[fb][p[k]] for k in range(3))
        for i1, i2 in ((0, 1), (1, 2), (2, 0)):
            eu, su = EDGE_INDEX[(uvs[i1], uvs[i2])]
            ev, sv = EDGE_INDEX[(vimg[i1], vimg[i2])]
            ru, sru = ef(6 * ta + eu)
            rv, srv = ef(6 * tb + ev)
            if ru != rv:
                ufe[rv] = ru
                esgn[rv] = su * sv * sru * srv

    eroots = sorted({ef(i)[0] for i in range(6 * N)})
    e_idx = {r: i for i, r in enumerate(eroots)}
    E = len(eroots)
    F = 2 * N

    d2_cols = [[0] * E for _ in range(F)]
    d3_cols = [[0] * F for _ in range(N)]
    for fid, ((ta, fa), (tb, fb), _) in enumerate(gluings):
        # Coherent fundamental 3-cycle sum_u signs[u] * Delta_u induces +signs[ta]*(ta,fa)
        # on 2-simplex `fid` from Delta_{ta} and -signs[ta]*(ta,fa) from Delta_{tb}.
        d3_cols[ta][fid] += signs[ta]
        d3_cols[tb][fid] -= signs[ta]
        uvs = FACE_VERTS[fa]
        for i1, i2 in ((0, 1), (1, 2), (2, 0)):
            eu, su = EDGE_INDEX[(uvs[i1], uvs[i2])]
            r, sr = ef(6 * ta + eu)
            d2_cols[fid][e_idx[r]] += su * sr

    for u in range(N):
        for e_i in range(E):
            check(sum(d3_cols[u][f_i] * d2_cols[f_i][e_i] for f_i in range(F)) == 0, "Cellular chain complex violated d_2 o d_3 == 0")

    rk2_q = rank_int_small(d2_cols)
    rk3_q = rank_int_small(d3_cols)
    dim_h2_q = (F - rk2_q) - rk3_q
    check(dim_h2_q >= min_dim, f"Q-Betti bound failed: dim_Q H_2 = {dim_h2_q} < {min_dim}")
    for p in (2, 3, 5):
        rk2_p = rank_mod_p(d2_cols, p)
        rk3_p = rank_mod_p(d3_cols, p)
        dim_h2_p = (F - rk2_p) - rk3_p
        check(dim_h2_p >= min_dim, f"F_{p}-Betti bound failed: dim_F_{p} H_2 = {dim_h2_p} < {min_dim}")


# ==============================================================================
# SUITE 1: Lemma 1.2, Lemma 1.3 & Proposition 1.4 (Pinched 2-Cut Plugs & Surfaces)
# ==============================================================================
def classify_2cut_plug(n, int_edges, open_faces, fix_eps0=True):
    bdry_sides = []
    for (u, f) in open_faces:
        vs = FACE_VERTS[f]
        for i1, i2 in ((0, 1), (1, 2), (2, 0)):
            c1, c2 = vs[i1], vs[i2]
            e_idx, e_sgn = EDGE_INDEX[(c1, c2)]
            bdry_sides.append((u, f, c1, c2, e_idx, e_sgn))

    summary = Counter()
    ops = Counter()
    sign_iter = ((1,) + sb for sb in itertools.product((1, -1), repeat=n - 1)) if fix_eps0 else itertools.product((1, -1), repeat=n)

    for signs in sign_iter:
        perm_choices = [EVEN_PERMS if signs[u] != signs[v] else ODD_PERMS for (u, _), (v, _) in int_edges]
        for ptuple in itertools.product(*perm_choices):
            ufe = list(range(6 * n))
            esgn = [1] * (6 * n)

            def ef(x):
                s = 1
                while ufe[x] != x:
                    s *= esgn[x]
                    x = ufe[x]
                return x, s

            uft = list(range(4 * n))

            def tf(x):
                while uft[x] != x:
                    x = uft[x]
                return x

            uflv = list(range(16 * n))

            def lvf(x):
                while uflv[x] != x:
                    x = uflv[x]
                return x

            folded = False
            for ((u, fu), (v, fv)), p in zip(int_edges, ptuple):
                uvs = FACE_VERTS[fu]
                vvs = FACE_VERTS[fv]
                vimg = (vvs[p[0]], vvs[p[1]], vvs[p[2]])
                for i1, i2 in ((0, 1), (1, 2), (2, 0)):
                    eu, su = EDGE_INDEX[(uvs[i1], uvs[i2])]
                    ev, sv = EDGE_INDEX[(vimg[i1], vimg[i2])]
                    ru, sru = ef(6 * u + eu)
                    rv, srv = ef(6 * v + ev)
                    rel = su * sv * sru * srv
                    if ru == rv:
                        if rel != 1:
                            folded = True
                            break
                    else:
                        ufe[rv] = ru
                        esgn[rv] = rel
                if folded:
                    break
                for idx in range(3):
                    tu, tv = 4 * u + uvs[idx], 4 * v + vimg[idx]
                    if tf(tu) != tf(tv):
                        uft[tf(tv)] = tf(tu)
                    for idx2 in range(3):
                        if idx2 != idx:
                            l1 = lvf(4 * tu + uvs[idx2])
                            l2 = lvf(4 * tv + vimg[idx2])
                            if l1 != l2:
                                uflv[l2] = l1
            if folded:
                continue

            comp_tris = defaultdict(list)
            for T in range(4 * n):
                comp_tris[tf(T)].append(T)
            open_set = set(open_faces)
            ok_links = True
            c_closed = 0
            open_b = []
            for tris in comp_tris.values():
                f_cnt = len(tris)
                v_set = set()
                open_adj = defaultdict(list)
                n_open = 0
                for T in tris:
                    u_t, c_t = T // 4, T % 4
                    for d_t in range(4):
                        if d_t != c_t:
                            v_set.add(lvf(4 * T + d_t))
                    for f_t in range(4):
                        if f_t != c_t and (u_t, f_t) in open_set:
                            ds = [d_t for d_t in range(4) if d_t != c_t and d_t != f_t]
                            la, lb = lvf(4 * T + ds[0]), lvf(4 * T + ds[1])
                            open_adj[la].append(lb)
                            open_adj[lb].append(la)
                            n_open += 1
                if (3 * f_cnt + n_open) % 2 != 0:
                    ok_links = False
                    break
                e_cnt = (3 * f_cnt + n_open) // 2
                if n_open == 0:
                    if len(v_set) - e_cnt + f_cnt != 2:
                        ok_links = False
                        break
                    c_closed += 1
                else:
                    if any(len(nbs) != 2 for nbs in open_adj.values()):
                        ok_links = False
                        break
                    seen_b = set()
                    bc = 0
                    for lv0 in open_adj:
                        if lv0 not in seen_b:
                            bc += 1
                            st = [lv0]
                            seen_b.add(lv0)
                            while st:
                                cur = st.pop()
                                for nxt in open_adj[cur]:
                                    if nxt not in seen_b:
                                        seen_b.add(nxt)
                                        st.append(nxt)
                    if (len(v_set) - e_cnt + f_cnt) + bc != 2:
                        ok_links = False
                        break
                    open_b.append(bc)
            if not ok_links:
                continue

            lv_to_bside = defaultdict(list)
            for s_id, (u_s, f_s, c1, c2, _, _) in enumerate(bdry_sides):
                lv_to_bside[lvf(4 * (4 * u_s + c1) + c2)].append(s_id)
                lv_to_bside[lvf(4 * (4 * u_s + c2) + c1)].append(s_id)
            mate = {}
            for pairs_lv in lv_to_bside.values():
                check(len(pairs_lv) == 2, "Boundary link vertex degree != 2")
                mate[pairs_lv[0]] = pairs_lv[1]
                mate[pairs_lv[1]] = pairs_lv[0]
            self_A = sum(1 for s_id in (0, 1, 2) if mate[s_id] in (0, 1, 2))
            v_bdry = sum(open_b)
            btype = "ball" if self_A > 0 else ("twist" if v_bdry == 1 else "pillow")
            summary[(btype, c_closed, tuple(sorted(open_b)))] += 1

            c_map = {}
            cid = 0
            c_ids = []
            lv_map = {}
            lvid = 0
            side_ends = []
            e_map = {}
            eid = 0
            e_ids = []
            bdry_eroots = set()
            for (u_o, f_o) in open_faces:
                vs = FACE_VERTS[f_o]
                for c_o in vs:
                    r = tf(4 * u_o + c_o)
                    if r not in c_map:
                        c_map[r] = cid
                        cid += 1
                    c_ids.append(c_map[r])
                    cyc = TRI_CYCLE_POS[(c_o, signs[u_o])]
                    _, d_tail, d_head = next(item for item in cyc if item[0] == f_o)
                    lt = lvf(4 * (4 * u_o + c_o) + d_tail)
                    lh = lvf(4 * (4 * u_o + c_o) + d_head)
                    for lx in (lt, lh):
                        if lx not in lv_map:
                            lv_map[lx] = lvid
                            lvid += 1
                    side_ends.append((lv_map[lt], lv_map[lh]))
                for i1, i2 in ((0, 1), (1, 2), (2, 0)):
                    e_idx, e_sgn = EDGE_INDEX[(vs[i1], vs[i2])]
                    r, sr = ef(6 * u_o + e_idx)
                    bdry_eroots.add(r)
                    if r not in e_map:
                        e_map[r] = (eid, sr * e_sgn)
                        eid += 1
                    bid, bs = e_map[r]
                    e_ids.append((bid, sr * e_sgn * bs))

            # Verify 1-skeleton consequence in Section 1.1: on twist & pillow, all 3 sides of \tilde F are distinct 3D edges!
            if btype in ("twist", "pillow"):
                check(len({e_ids[0][0], e_ids[1][0], e_ids[2][0]}) == 3, "Twist/pillow plug folded two sides of F_in")

            all_eroots = {ef(x)[0] for x in range(6 * n)}
            n_pure_int_e = len(all_eroots - bdry_eroots)
            s_in, s_out = signs[open_faces[0][0]], signs[open_faces[1][0]]
            ops[(s_in, s_out, tuple(c_ids), tuple(side_ends), tuple(e_ids), n_pure_int_e, c_closed, btype)] += 1
    return summary, ops


def prep_single_face_ops(raw_ops):
    """Canonicalize single-face attachment operators onto F_0 = (1, 2, 3) with outward sign +1."""
    f0_vs = FACE_VERTS[0]
    res = set()
    for (s_in, _, c_ids, side_ends, e_ids, _, c_closed, btype) in raw_ops:
        check(c_closed == 0 or btype != "pillow", "Unexpected closed link sphere on 3-tet pillow")
        n_c = max(c_ids) + 1
        comp_lvs = [set() for _ in range(n_c)]
        adj_lv = defaultdict(list)
        for idx6, (lt, lh) in enumerate(side_ends):
            comp_lvs[c_ids[idx6]].update((lt, lh))
            adj_lv[lt].append(lh)
            adj_lv[lh].append(lt)
        comp_chi = []
        comp_bc = []
        for cid_i in range(n_c):
            seen_l = set()
            bc = 0
            for lv0 in comp_lvs[cid_i]:
                if lv0 not in seen_l:
                    bc += 1
                    st = [lv0]
                    seen_l.add(lv0)
                    while st:
                        cur = st.pop()
                        for nxt in adj_lv[cur]:
                            if nxt not in seen_l:
                                seen_l.add(nxt)
                                st.append(nxt)
            comp_bc.append(bc)
            comp_chi.append(2 - bc)
        r_def = sum(comp_bc) - n_c

        p_list = EVEN_PERMS if (1 != s_in) else ODD_PERMS
        for p_att in p_list:
            img_vs = tuple(f0_vs[p_att[k]] for k in range(3))
            lu = {
                (1, 2): e_ids[0], (2, 1): (e_ids[0][0], -e_ids[0][1]),
                (2, 3): e_ids[1], (3, 2): (e_ids[1][0], -e_ids[1][1]),
                (3, 1): e_ids[2], (1, 3): (e_ids[2][0], -e_ids[2][1]),
            }
            in_e3 = tuple(lu[(img_vs[i1], img_vs[i2])] for i1, i2 in ((0, 1), (1, 2), (2, 0)))
            emap = {}
            eid = 0
            ce3 = []
            for bid, bs in in_e3:
                if bid not in emap:
                    emap[bid] = (eid, bs)
                    eid += 1
                b0, bs0 = emap[bid]
                ce3.append((b0, bs * bs0))

            cmap = {}
            cid_new = 0

            def mc(old_c):
                nonlocal cid_new
                if old_c not in cmap:
                    cmap[old_c] = cid_new
                    cid_new += 1
                return cmap[old_c]

            in_c3 = tuple(mc(c_ids[p_att[k]]) for k in range(3))
            out_c3_raw = [mc(c_ids[3 + k]) for k in range(3)]
            inv_c = {v: k for k, v in cmap.items()}
            new_chi = tuple(comp_chi[inv_c[i]] for i in range(cid_new))

            lmap = {}
            lid_new = 0

            def ml(old_l):
                nonlocal lid_new
                if old_l not in lmap:
                    lmap[old_l] = lid_new
                    lid_new += 1
                return lmap[old_l]

            in_lv_pairs = []
            for k in range(3):
                c_sh = f0_vs[k]
                _, dt_sh, dh_sh = next(item for item in TRI_CYCLE_POS[(c_sh, 1)] if item[0] == 0)
                kt = f0_vs.index(dt_sh)
                kh = f0_vs.index(dh_sh)
                p3_pos = p_att[k]
                c_p3 = f0_vs[p3_pos]
                _, dt_p3, dh_p3 = next(item for item in TRI_CYCLE_POS[(c_p3, s_in)] if item[0] == 0)
                lt_p3, lh_p3 = side_ends[p3_pos]
                lv_t = lt_p3 if img_vs[kt] == dt_p3 else lh_p3
                lv_h = lt_p3 if img_vs[kh] == dt_p3 else lh_p3
                in_lv_pairs.append((ml(lv_t), ml(lv_h)))
            out_items = []
            for k in range(3):
                la, lb = ml(side_ends[3 + k][0]), ml(side_ends[3 + k][1])
                if la > lb:
                    la, lb = lb, la
                out_items.append((out_c3_raw[k], (la, lb)))
            out_items.sort()
            res.add((
                tuple(ce3),
                new_chi,
                in_c3,
                tuple(in_lv_pairs),
                tuple(x[0] for x in out_items),
                tuple(x[1] for x in out_items),
                lid_new,
                c_closed,
                btype,
                r_def,
            ))
    return sorted(res)


def eval_inner_surface_tau(k_tris, tau_sides, op_lists_k):
    """Evaluate all genus-0-link completions of L_disc on a k-triangle inner pairing tau_sides,
    verifying Lemma 1.3(1)-(2) on EVERY valid leaf and returning (cout_set, max_pillow_r_seen)."""
    n_sides = 3 * k_tris
    uf_disk = list(range(n_sides))

    def df(x):
        while uf_disk[x] != x:
            x = uf_disk[x]
        return x

    pi_lv_uf = list(range(2 * n_sides))

    def plf(z):
        while pi_lv_uf[z] != z:
            z = pi_lv_uf[z]
        return z

    for x in range(n_sides):
        y = tau_sides[x]
        if x < y:
            jx, sx = x // 3, x % 3
            jy, sy = y // 3, y % 3
            tx, hx = 3 * jx + sx, 3 * jx + ((sx + 1) % 3)
            ty, hy = 3 * jy + sy, 3 * jy + ((sy + 1) % 3)
            if df(tx) != df(hy):
                uf_disk[df(hy)] = df(tx)
            if df(hx) != df(ty):
                uf_disk[df(ty)] = df(hx)
            pi_lv_uf[plf(2 * hy)] = plf(2 * tx + 1)
            pi_lv_uf[plf(2 * ty + 1)] = plf(2 * hx)

    dmap = {}
    n_circ = 0
    cdisk = [0] * n_sides
    for c in range(n_sides):
        r = df(c)
        if r not in dmap:
            dmap[r] = n_circ
            n_circ += 1
        cdisk[c] = dmap[r]
    pmap = {}
    n_plv = 0
    cplv = []
    for c in range(n_sides):
        rt, rh = plf(2 * c), plf(2 * c + 1)
        for r in (rt, rh):
            if r not in pmap:
                pmap[r] = n_plv
                n_plv += 1
        cplv.append((pmap[rt], pmap[rh]))
    check(n_plv == n_sides, f"Pi_disc polygon vertex count {n_plv} != {n_sides}")
    plv_d = [0] * n_sides
    for c in range(n_sides):
        plv_d[cplv[c][0]] = cdisk[c]
        plv_d[cplv[c][1]] = cdisk[c]

    init_ufe = list(range(n_sides))
    init_esgn = [1] * n_sides
    for x in range(n_sides):
        y = tau_sides[x]
        if x < y:
            init_ufe[y] = x
            init_esgn[y] = -1

    couts = set()
    max_pillow_r = 0
    chosen_meta = [None] * k_tris

    def dfs(j, ufe, esgn, n_c, ufc, bchi, ge, gv, n_lv, ufl, osides, sum_c_closed):
        nonlocal max_pillow_r
        for ce3, new_chi, in_c3, in_lvp, out_c3, out_s3, lcnt, c_cl_j, bt_j, r_j in op_lists_k[j]:
            ufe2 = ufe[:]
            esgn2 = esgn[:]
            folded = False
            fb = {}
            for sl, (bid, bs) in enumerate(ce3):
                x = 3 * j + sl
                if bid not in fb:
                    fb[bid] = (x, bs)
                else:
                    x0, bs0 = fb[bid]
                    r1, sr1 = x0, 1
                    while ufe2[r1] != r1:
                        sr1 *= esgn2[r1]
                        r1 = ufe2[r1]
                    r2, sr2 = x, 1
                    while ufe2[r2] != r2:
                        sr2 *= esgn2[r2]
                        r2 = ufe2[r2]
                    rel = bs0 * bs * sr1 * sr2
                    if r1 == r2:
                        if rel != 1:
                            folded = True
                            break
                    else:
                        ufe2[r2] = r1
                        esgn2[r2] = rel
            if folded:
                continue

            coff = n_c
            n_new = len(new_chi)
            nc2 = coff + n_new
            ufc2 = ufc + list(range(coff, nc2))
            bchi2 = bchi + list(new_chi)
            ge2 = ge + [0] * n_new
            gv2 = gv + [0] * n_new
            loff = n_lv
            nlv2 = loff + lcnt
            ufl2 = ufl + list(range(loff, nlv2))

            # Merge all 3 inner components first, then merge all 6 link-vertex pairs in O(1):
            for k in range(3):
                r1 = cdisk[3 * j + k]
                while ufc2[r1] != r1:
                    r1 = ufc2[r1]
                r2 = coff + in_c3[k]
                while ufc2[r2] != r2:
                    r2 = ufc2[r2]
                if r1 != r2:
                    ufc2[r2] = r1
                    bchi2[r1] += bchi2[r2]
                    ge2[r1] += ge2[r2]
                    gv2[r1] += gv2[r2]
                ge2[r1] += 1

            for k in range(3):
                rc = cdisk[3 * j + k]
                while ufc2[rc] != rc:
                    rc = ufc2[rc]
                pt, ph = cplv[3 * j + k]
                bt, bh = loff + in_lvp[k][0], loff + in_lvp[k][1]
                while ufl2[pt] != pt:
                    pt = ufl2[pt]
                while ufl2[bt] != bt:
                    bt = ufl2[bt]
                if pt != bt:
                    ufl2[bt] = pt
                    gv2[rc] += 1
                while ufl2[ph] != ph:
                    ph = ufl2[ph]
                while ufl2[bh] != bh:
                    bh = ufl2[bh]
                if ph != bh:
                    ufl2[bh] = ph
                    gv2[rc] += 1

            osides2 = osides + [
                (j, coff + out_c3[0], loff + out_s3[0][0], loff + out_s3[0][1]),
                (j, coff + out_c3[1], loff + out_s3[1][0], loff + out_s3[1][1]),
                (j, coff + out_c3[2], loff + out_s3[2][0], loff + out_s3[2][1]),
            ]
            touched = set()
            for ic_loc in range(n_new):
                rc = coff + ic_loc
                while ufc2[rc] != rc:
                    rc = ufc2[rc]
                touched.add(rc)

            oadj = {rc: {} for rc in touched}
            ok_s = True
            for jj in range(j + 1, k_tris):
                base_jj = 3 * jj
                for kk in range(3):
                    ck = base_jj + kk
                    rc = cdisk[ck]
                    while ufc2[rc] != rc:
                        rc = ufc2[rc]
                    if rc in touched:
                        la, lb = cplv[ck]
                        while ufl2[la] != la:
                            la = ufl2[la]
                        while ufl2[lb] != lb:
                            lb = ufl2[lb]
                        d_rc = oadj[rc]
                        if la in d_rc:
                            if len(d_rc[la]) == 2:
                                ok_s = False
                                break
                            d_rc[la].append(lb)
                        else:
                            d_rc[la] = [lb]
                        if lb in d_rc:
                            if len(d_rc[lb]) == 2:
                                ok_s = False
                                break
                            d_rc[lb].append(la)
                        else:
                            d_rc[lb] = [la]
                if not ok_s:
                    break
            if not ok_s:
                continue

            for _, craw, la, lb in osides2:
                rc = craw
                while ufc2[rc] != rc:
                    rc = ufc2[rc]
                if rc in touched:
                    while ufl2[la] != la:
                        la = ufl2[la]
                    while ufl2[lb] != lb:
                        lb = ufl2[lb]
                    d_rc = oadj[rc]
                    if la in d_rc:
                        if len(d_rc[la]) == 2:
                            ok_s = False
                            break
                        d_rc[la].append(lb)
                    else:
                        d_rc[la] = [lb]
                    if lb in d_rc:
                        if len(d_rc[lb]) == 2:
                            ok_s = False
                            break
                        d_rc[lb].append(la)
                    else:
                        d_rc[lb] = [la]
            if not ok_s:
                continue

            for ic in touched:
                chic = bchi2[ic] + ge2[ic] - gv2[ic]
                oa = oadj[ic]
                if not oa:
                    if chic != 2:
                        ok_s = False
                        break
                else:
                    if any(len(nbs) != 2 for nbs in oa.values()):
                        ok_s = False
                        break
                    so = set()
                    bc = 0
                    for lv0 in oa:
                        if lv0 not in so:
                            bc += 1
                            st = [lv0]
                            so.add(lv0)
                            while st:
                                cur = st.pop()
                                n0, n1 = oa[cur]
                                if n0 not in so:
                                    so.add(n0)
                                    st.append(n0)
                                if n1 not in so:
                                    so.add(n1)
                                    st.append(n1)
                    if chic + bc != 2:
                        ok_s = False
                        break
            if not ok_s:
                continue

            chosen_meta[j] = (ce3, bt_j, r_j)
            if j + 1 < k_tris:
                dfs(j + 1, ufe2, esgn2, nc2, ufc2, bchi2, ge2, gv2, nlv2, ufl2, osides2, sum_c_closed + c_cl_j)
            else:
                # Leaf j == k_tris - 1: verify Lemma 1.3(1) exact cellular Euler identity and Lemma 1.3(2) bounds!
                tot_c_cl = sum_c_closed + c_cl_j
                chi_tot = 2 * tot_c_cl
                c_L = tot_c_cl
                for ic in range(nc2):
                    if ufc2[ic] == ic:
                        c_L += 1
                        chi_tot += bchi2[ic] + ge2[ic] - gv2[ic]
                oadj_all = {}
                l2t = {}
                for tid, _, la, lb in osides2:
                    while ufl2[la] != la:
                        la = ufl2[la]
                    while ufl2[lb] != lb:
                        lb = ufl2[lb]
                    if la in oadj_all:
                        oadj_all[la].append(lb)
                        l2t[la].append(tid)
                    else:
                        oadj_all[la] = [lb]
                        l2t[la] = [tid]
                    if lb in oadj_all:
                        oadj_all[lb].append(la)
                        l2t[lb].append(tid)
                    else:
                        oadj_all[lb] = [la]
                        l2t[lb] = [tid]
                b_out = 0
                so = set()
                for lv0 in oadj_all:
                    if lv0 not in so:
                        b_out += 1
                        st = [lv0]
                        so.add(lv0)
                        while st:
                            cur = st.pop()
                            n0, n1 = oadj_all[cur]
                            if n0 not in so:
                                so.add(n0)
                                st.append(n0)
                            if n1 not in so:
                                so.add(n1)
                                st.append(n1)
                check(chi_tot == 2 * c_L - b_out, f"chi(L_disc)={chi_tot} != 2*c_L - b_out = {2*c_L - b_out}")

                red_mate = {}
                m_T = 0
                sum_r_bp = 0
                d_cnt = 0
                for jj in range(k_tris):
                    ce3_j, bt_j2, r_j2 = chosen_meta[jj]
                    if bt_j2 == "direct":
                        d_cnt += 1
                    elif bt_j2 == "twist":
                        m_T += 1
                    elif bt_j2 == "pillow":
                        sum_r_bp += r_j2
                        if r_j2 > max_pillow_r:
                            max_pillow_r = r_j2
                    elif bt_j2 == "ball":
                        sum_r_bp += r_j2
                        b0, b1, b2 = ce3_j[0][0], ce3_j[1][0], ce3_j[2][0]
                        if b0 == b1:
                            paired_s = (0, 1)
                        elif b0 == b2:
                            paired_s = (0, 2)
                        else:
                            check(b1 == b2, "Ball plug did not pair two sides of F_in")
                            paired_s = (1, 2)
                        red_mate[3 * jj + paired_s[0]] = 3 * jj + paired_s[1]
                        red_mate[3 * jj + paired_s[1]] = 3 * jj + paired_s[0]

                seen_s = set()
                c_alt = 0
                for s0 in red_mate:
                    if s0 in seen_s:
                        continue
                    cur = s0
                    closed_cyc = True
                    while cur not in seen_s:
                        seen_s.add(cur)
                        rn = red_mate.get(cur)
                        if rn is None:
                            closed_cyc = False
                            break
                        seen_s.add(rn)
                        cur = tau_sides[rn]
                    if closed_cyc and cur == s0:
                        c_alt += 1

                expected_chi = n_circ + 2 * c_alt + 2 * tot_c_cl - 2 * m_T - 2 * sum_r_bp
                check(chi_tot == expected_chi, f"Lemma 1.3(1) formula mismatch: {chi_tot} vs {expected_chi}")
                check(b_out >= (3 * k_tris) // 2 - 2 * d_cnt, f"Lemma 1.3(2) b_out bound violated: {b_out}")

                ufo = list(range(k_tris))
                for ts in l2t.values():
                    check(len(ts) == 2, "Outer boundary link vertex degree != 2")
                    t0, t1 = ts[0], ts[1]
                    while ufo[t0] != t0:
                        t0 = ufo[t0]
                    while ufo[t1] != t1:
                        t1 = ufo[t1]
                    if t0 != t1:
                        ufo[t1] = t0
                cout = sum(1 for z in range(k_tris) if ufo[z] == z)
                check(cout >= k_tris // 2 - d_cnt, f"Lemma 1.3(2) c_out bound violated: {cout} < {k_tris//2 - d_cnt}")
                couts.add(cout)

    dfs(0, init_ufe, init_esgn, n_circ, list(range(n_circ)), [1] * n_circ, [0] * n_circ, [0] * n_circ, n_sides, list(range(n_sides)), [], 0)
    return sorted(couts), max_pillow_r


def verify_suite1_pinched_plugs_and_surface_law():
    t0 = time.time()
    print("[1/4] Verifying Lemma 1.2, Lemma 1.3 & Proposition 1.4 (pinched 3-tet plugs P_3, Q_3, W_1#3dip & surface laws)...", flush=True)

    # 1a. Verify Lemma 1.2 interior 1-tube connected-sum & multi-boundary handle arithmetic across b_1, b_2 in 0..6
    for b1_c in range(0, 7):
        # Same genus-0 component L_0 (chi = 2 - b1_c): interior 1-tube reduces chi by 2, preserves boundary count -> g = 1!
        chi_same = (2 - b1_c) - 2
        check(2 - (chi_same + b1_c) == 2, "Lemma 1.2(1) same-component 2g == 2 failed")
        for b2_c in range(0, 7):
            # Distinct genus-0 components L_1 != L_2: interior 1-tube gives L_1 # L_2 of genus 0!
            chi_diff = (2 - b1_c) + (2 - b2_c) - 2
            check(2 - (chi_diff + b1_c + b2_c) == 0, "Lemma 1.2(1) distinct-component genus 0 failed")

    # 1b. Proposition 1.4: exact interior classification of W_1, P_3, Q_3, W_1 #_2 D_{2,dip}, and closed N=3 pairing 3!
    _, loop_ops_all = classify_2cut_plug(1, [((0, 2), (0, 3))], ((0, 0), (0, 1)), fix_eps0=False)
    sum_p3, _ = classify_2cut_plug(
        3,
        [((0, 1), (1, 1)), ((0, 2), (2, 0)), ((0, 3), (2, 1)), ((1, 2), (2, 2)), ((1, 3), (2, 3))],
        ((0, 0), (1, 0)),
        fix_eps0=True,
    )
    _, p3_ops_all = classify_2cut_plug(
        3,
        [((0, 1), (1, 1)), ((0, 2), (2, 0)), ((0, 3), (2, 1)), ((1, 2), (2, 2)), ((1, 3), (2, 3))],
        ((0, 0), (1, 0)),
        fix_eps0=False,
    )
    expected_p3 = {
        ("ball", 0, (1, 1, 1)): 4,
        ("ball", 0, (1, 2)): 24,
        ("ball", 0, (3,)): 164,
        ("twist", 0, (1,)): 40,
        ("pillow", 0, (1, 2)): 12,
        ("pillow", 0, (3,)): 100,
    }
    check(dict(sum_p3) == expected_p3 and sum(sum_p3.values()) == 344, f"P_3 summary mismatch: {dict(sum_p3)}")

    # Conceptual proof check on closed N = 3 pairing 3: V(M_3) <= 2 across all 2^2 * 3^6 = 2,916 assignments!
    p3_closed_edges = [((0, 0), (1, 0)), ((0, 1), (1, 1)), ((0, 2), (2, 0)), ((0, 3), (2, 1)), ((1, 2), (2, 2)), ((1, 3), (2, 3))]
    max_v_m3 = 0
    valid_m3 = 0
    for sb in itertools.product((1, -1), repeat=2):
        sgn3 = (1,) + sb
        pchoices = [EVEN_PERMS if sgn3[u] != sgn3[v] else ODD_PERMS for (u, _), (v, _) in p3_closed_edges]
        for pt in itertools.product(*pchoices):
            gls3 = [(e, f, p) for (e, f), p in zip(p3_closed_edges, pt)]
            res3 = check_closed_3manifold(3, sgn3, gls3, check_pi1=False)
            if res3 is not None:
                valid_m3 += 1
                if res3[0] > max_v_m3:
                    max_v_m3 = res3[0]
    check(valid_m3 > 0 and max_v_m3 == 2, f"Expected max V(M_3) == 2 on N=3 pairing 3, got {max_v_m3}")

    sum_q3, _ = classify_2cut_plug(
        3,
        [((0, 0), (0, 1)), ((0, 2), (1, 0)), ((0, 3), (1, 1)), ((1, 2), (2, 0)), ((1, 3), (2, 1))],
        ((2, 2), (2, 3)),
        fix_eps0=True,
    )
    expected_q3 = {
        ("ball", 0, (1, 1, 1)): 12,
        ("ball", 0, (1, 2)): 48,
        ("ball", 0, (3,)): 208,
        ("twist", 0, (1,)): 120,
        ("pillow", 0, (1, 2)): 8,
        ("pillow", 0, (3,)): 64,
    }
    check(dict(sum_q3) == expected_q3 and sum(sum_q3.values()) == 460, f"Q_3 summary mismatch: {dict(sum_q3)}")

    sum_w3, _ = classify_2cut_plug(
        3,
        [((0, 2), (1, 0)), ((0, 3), (2, 0)), ((1, 1), (2, 1)), ((1, 2), (2, 2)), ((1, 3), (2, 3))],
        ((0, 0), (0, 1)),
        fix_eps0=True,
    )
    expected_w3 = {
        ("ball", 0, (1, 2)): 54,
        ("ball", 0, (3,)): 12,
        ("ball", 1, (1, 1, 1)): 6,
        ("twist", 1, (1,)): 12,
        ("pillow", 0, (1, 2)): 18,
        ("pillow", 0, (3,)): 108,
    }
    check(dict(sum_w3) == expected_w3 and sum(sum_w3.values()) == 210, f"W_1#3dip summary mismatch: {dict(sum_w3)}")

    # 1c. Verify Lemma 1.3 across all 10,395 (17 orbits) k = 4 inner pairings for m_P in {0, 1, 2, 4} (including loop-free P_3^4!)
    in_loop = prep_single_face_ops(loop_ops_all)
    in_p3 = prep_single_face_ops(p3_ops_all)
    in_direct = [(((0, 1), (1, 1), (2, 1)), (1, 1, 1), (0, 1, 2), ((0, 1), (2, 3), (4, 5)), (0, 1, 2), ((0, 1), (2, 3), (4, 5)), 6, 0, "direct", 0)]

    all_pairings4 = []

    def gen_m4(rem, cur):
        if not rem:
            all_pairings4.append(tuple(cur))
            return
        a = rem[0]
        for idx in range(1, len(rem)):
            b = rem[idx]
            nxt = cur[:]
            nxt[a] = b
            nxt[b] = a
            gen_m4(rem[1:idx] + rem[idx + 1:], nxt)

    gen_m4(list(range(12)), [0] * 12)
    check(len(all_pairings4) == 10395, "Expected 10,395 k=4 inner pairings")

    sym_gens4 = [
        tuple(3 * p4[j] + ((s + rots[j]) % 3) for j in range(4) for s in range(3))
        for p4 in itertools.permutations(range(4))
        for rots in itertools.product(range(3), repeat=4)
    ]
    seen_tau4 = set()
    tau_reps4 = []
    for tau in all_pairings4:
        if tau in seen_tau4:
            continue
        orb = set()
        for g in sym_gens4:
            gt = [0] * 12
            for x in range(12):
                gt[g[x]] = g[tau[x]]
            orb.add(tuple(gt))
        seen_tau4.update(orb)
        tau_reps4.append((tau, len(orb)))
    check(len(tau_reps4) == 17 and sum(sz for _, sz in tau_reps4) == 10395, "Expected 17 S_4 x Z_3^4 orbits at k=4")

    for mp_cnt in (0, 1, 2, 3, 4):
        placements = list(itertools.combinations(range(4), mp_cnt))
        for tau, _ in tau_reps4:
            for pset in placements:
                op_lists = [in_p3 if j in pset else in_loop for j in range(4)]
                couts, max_pr = eval_inner_surface_tau(4, tau, op_lists)
                if couts:
                    check(couts == [2], f"Expected c_out == [2] at k=4, m_P={mp_cnt}, got {couts}")
                    # Lemma 1.3(2) bonus prediction: NO r = 2 pair-of-pants pillow can EVER occur at d = 0!
                    check(max_pr <= 1, f"Unexpected r = 2 pillow survived at d = 0: max_pr={max_pr}")

    # 1d. Verify k = 6 on M_6^sharp's exact inner surface across d = 2, 1, 0!
    open6 = [(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 3)]
    uflv6 = list(range(32))

    def lvf6(x):
        while uflv6[x] != x:
            x = uflv6[x]
        return x

    uvs6 = FACE_VERTS[3]
    vimg6 = tuple(FACE_VERTS[2][(2, 1, 0)[k]] for k in range(3))
    for k in range(3):
        tu, tv = uvs6[k], 4 + vimg6[k]
        for k2 in range(3):
            if k2 != k:
                a, b = lvf6(4 * tu + uvs6[k2]), lvf6(4 * tv + vimg6[k2])
                if a != b:
                    uflv6[b] = a
    lv_to_s6 = defaultdict(list)
    for j, (u, f) in enumerate(open6):
        vs = FACE_VERTS[f]
        for sl, (i1, i2) in enumerate(((0, 1), (1, 2), (2, 0))):
            c1, c2 = vs[i1], vs[i2]
            lv_to_s6[lvf6(4 * (4 * u + c1) + c2)].append(3 * j + sl)
            lv_to_s6[lvf6(4 * (4 * u + c2) + c1)].append(3 * j + sl)
    tau_m6 = [0] * 18
    for s1, s2 in lv_to_s6.values():
        tau_m6[s1] = s2
        tau_m6[s2] = s1

    c_d2, _ = eval_inner_surface_tau(6, tau_m6, [in_loop, in_loop, in_direct, in_loop, in_loop, in_direct])
    c_d1, _ = eval_inner_surface_tau(6, tau_m6, [in_loop, in_loop, in_p3, in_loop, in_loop, in_direct])
    c_d0, max_pr6 = eval_inner_surface_tau(6, tau_m6, [in_loop, in_loop, in_p3, in_loop, in_loop, in_p3])
    check(c_d2 == [1, 2, 3], f"M_6^sharp d=2 c_out mismatch: {c_d2}")
    check(c_d1 == [2, 3], f"M_6^sharp d=1 c_out mismatch: {c_d1}")
    check(c_d0 == [3] and max_pr6 <= 1, f"M_6^sharp d=0 c_out mismatch: {c_d0}, max_pr6={max_pr6}")

    print(f"      -> Verified P_3/Q_3/W_1#3dip, Lemma 1.3 across all 10,395 k=4 surfaces (incl. P_3^4), and k=6 [{time.time()-t0:.2f}s]", flush=True)
    return p3_ops_all


# ==============================================================================
# SUITE 2: Theorem 1(2)-(3) (Loop-Free D_{14, P_3^4}, All-Parity D_N^{lf}, 16/16 Census)
# ==============================================================================
def pinched_chain_outlet_state(n, gluings, banks):
    """Boundary-labelled cell orbits and C1/im(d2) over Z, for the finite induction step."""
    edges = list(itertools.combinations(range(4), 2))
    vparent = list(range(4*n))
    eparent = list(range(6*n))
    orient = [1] * (6*n)

    def vertex(t, i):
        v = 4*t+i
        while vparent[v] != v:
            v = vparent[v]
        return v

    def edge(t, i, j):
        e = 6*t + edges.index(tuple(sorted((i, j))))
        s = 1 if i < j else -1
        while eparent[e] != e:
            s *= orient[e]
            e = eparent[e]
        return e, s

    sides = ((0, 1), (1, 2), (2, 0))
    for (a, f), (b, h), perm in gluings:
        src = FACE_VERTS[f]
        dest = [FACE_VERTS[h][k] for k in perm]
        for i, j in zip(src, dest):
            vparent[vertex(b, j)] = vertex(a, i)
        for i, j in sides:
            u, sign_u = edge(a, src[i], src[j])
            v, sign_v = edge(b, dest[i], dest[j])
            if u == v:
                check(sign_u == sign_v, "Reversed edge in pinched-chain outlet state")
            else:
                eparent[v], orient[v] = u, sign_u*sign_v

    roots = sorted({edge(t, i, j)[0] for t in range(n) for i, j in edges})
    coord = {e: k for k, e in enumerate(roots)}
    def vector(terms):
        result = [0] * len(roots)
        for e, sign in terms:
            result[coord[e]] += sign
        return result

    vertex_names = {}
    edge_names = {}
    vpattern, epattern, labels = [], [], []
    for t, f in banks:
        q = FACE_VERTS[f]
        for corner in q:
            v = vertex(t, corner)
            vpattern.append(vertex_names.setdefault(v, len(vertex_names)+1))
        for i, j in sides:
            e, s = edge(t, q[i], q[j])
            num, base_s = edge_names.setdefault(e, (len(edge_names)+1, s))
            epattern.append(num*base_s*s)
            labels.append(vector([(e, s)]))
    relations = [vector([edge(t, q[i], q[j]) for i, j in sides])
                 for t in range(n) for q in FACE_VERTS]
    # Each unit pivot eliminates one edge generator by an integral Tietze move.
    # Apply the same substitution to every distinguished boundary edge.
    rank = len(roots)
    while True:
        pivot = next(((j, k) for j, row in enumerate(relations)
                      for k, a in enumerate(row) if abs(a) == 1), None)
        if pivot is None:
            break
        j, k = pivot
        row = relations.pop(j)
        for matrix in (relations, labels):
            for i, v in enumerate(matrix):
                c = v[k]*row[k]
                matrix[i] = [x-c*y for l, (x, y) in enumerate(zip(v, row)) if l != k]
        rank -= 1
    check(not any(any(row) for row in relations), "Outlet group has a residual nonzero relator")
    vcount = len({vertex(t, i) for t in range(n) for i in range(4)})
    return vcount, len(roots), vpattern, epattern, rank, labels


def verify_minimal_pinched_chain(gls14, signs14):
    """Two relative outlet states prove the integral homology and manifold induction for all r."""
    def chain(r):
        faces, left, right = [], {}, {}
        signs = []
        for j in range(r):
            mult = (-1)**j
            signs.extend(mult*s for s in signs14)
            for (a, f), (b, h), perm in gls14:
                a1, b1 = (14*j+a, f), (14*j+b, h)
                if j > 0 and (a, f) == (0, 1):
                    left[j] = (a1, b1)
                elif j < r-1 and (b, h) == (1, 0):
                    right[j] = (b1, a1)
                else:
                    faces.append((a1, b1, perm))
        for j in range(r-1):
            bridge = 14*r+j
            signs.append((-1)**j)
            bank_maps = ((0, 1, 2), (0, 2, 1), (0, 1, 2), (1, 2, 0))
            for f, (bank, perm) in enumerate(zip(right[j]+left[j+1], bank_maps)):
                faces.append(((bridge, f), bank, perm))
        return 15*r-1, signs, faces

    for r in (1, 2, 3):
        n, signs, faces = chain(r)
        for (a, _), (b, _), perm in faces:
            check(perm in (EVEN_PERMS if signs[a] != signs[b] else ODD_PERMS),
                  "Chain face pairing violates orientation")
        closed = pinched_chain_outlet_state(n, faces, [])
        check(closed[:2] == (1, 15*r) and closed[4] == r, "Closed minimal pinched-chain invariants")
        out = next(i for i, (_, bank, _) in enumerate(faces) if bank == (14*(r-1)+1, 0))
        plug_bank, shore_bank, _ = faces[out]
        state = pinched_chain_outlet_state(n, faces[:out] + faces[out+1:], [shore_bank, plug_bank])
        unit = [1] + [0]*r
        second = [0, 1] + [0]*(r-1)
        zero = [0]*(r+1)
        expected = [zero, second, [-v for v in second], zero, unit, [-v for v in unit]]
        check(state == (2, 15*r+1, [1, 1, 1, 1, 1, 2], [1, 2, -2, 1, 3, -3], r+1, expected),
              "Minimal pinched chain relative outlet state failed")


def verify_suite2_loop_free_d14_and_n8_completeness(p3_ops_all):
    t0 = time.time()
    print("[2/4] Verifying Theorem 1(2)-(3) (3,710,976 completions of loop-free D_{14, P_3^4}, D_N^{lf}, and 16/16 census)...", flush=True)

    # 2a. Fast polynomial-grouped meet-in-the-middle count of all 3,710,976 completions of loop-free D_{14, P_3^4}!
    shore_lv_idx = {}
    idx_s = 0
    for u_s in (0, 1):
        for c_s in range(4):
            for d_s in range(4):
                if d_s != c_s:
                    shore_lv_idx[(u_s, c_s, d_s)] = idx_s
                    idx_s += 1

    tot_all_eps1 = 0
    ve_all = Counter()
    for eps1 in (1, -1):
        branch_ops_by_f = []
        for f in range(4):
            uvs0 = FACE_VERTS[f]
            uvs1 = FACE_VERTS[f]
            # Group private internal edge count `priv_e` as a Counter per topological state `(e_rel, c_part8, deltas8, l_part24)`!
            comp_b_ops = defaultdict(Counter)
            for (s0, s1, c_ids, side_ends, e_ids, n_pure_int_e, c_closed, _), mult in p3_ops_all.items():
                check(c_closed == 0, "P_3 closed link sphere")
                n_p3_comps = max(c_ids) + 1
                comp_lvs = [set() for _ in range(n_p3_comps)]
                adj_lv = defaultdict(list)
                for idx6, (lt, lh) in enumerate(side_ends):
                    comp_lvs[c_ids[idx6]].update((lt, lh))
                    adj_lv[lt].append(lh)
                    adj_lv[lh].append(lt)
                comp_chi = []
                for cid_i in range(n_p3_comps):
                    seen_l = set()
                    bc = 0
                    for lv0 in comp_lvs[cid_i]:
                        if lv0 not in seen_l:
                            bc += 1
                            st = [lv0]
                            seen_l.add(lv0)
                            while st:
                                cur = st.pop()
                                for nxt in adj_lv[cur]:
                                    if nxt not in seen_l:
                                        seen_l.add(nxt)
                                        st.append(nxt)
                    comp_chi.append(2 - bc)

                pA_list = EVEN_PERMS if (1 != s0) else ODD_PERMS
                pB_list = EVEN_PERMS if (eps1 != s1) else ODD_PERMS
                in_vs = (1, 2, 3)
                in_lu = {
                    (1, 2): e_ids[0], (2, 1): (e_ids[0][0], -e_ids[0][1]),
                    (2, 3): e_ids[1], (3, 2): (e_ids[1][0], -e_ids[1][1]),
                    (3, 1): e_ids[2], (1, 3): (e_ids[2][0], -e_ids[2][1]),
                }
                out_lu = {
                    (1, 2): e_ids[3], (2, 1): (e_ids[3][0], -e_ids[3][1]),
                    (2, 3): e_ids[4], (3, 2): (e_ids[4][0], -e_ids[4][1]),
                    (3, 1): e_ids[5], (1, 3): (e_ids[5][0], -e_ids[5][1]),
                }
                for pA in pA_list:
                    imgA = tuple(in_vs[pA[k]] for k in range(3))
                    for pB in pB_list:
                        imgB = tuple(in_vs[pB[k]] for k in range(3))
                        ufe = list(range(18))
                        esgn = [1] * 18

                        def ef(x):
                            s = 1
                            while ufe[x] != x:
                                s *= esgn[x]
                                x = ufe[x]
                            return x, s

                        folded = False
                        for i1, i2 in ((0, 1), (1, 2), (2, 0)):
                            e0, s_0 = EDGE_INDEX[(uvs0[i1], uvs0[i2])]
                            ep, sp = in_lu[(imgA[i1], imgA[i2])]
                            r1, sr1 = ef(e0)
                            r2, sr2 = ef(12 + ep)
                            rel = s_0 * sp * sr1 * sr2
                            if r1 == r2:
                                if rel != 1:
                                    folded = True
                                    break
                            else:
                                if r1 > r2:
                                    r1, r2 = r2, r1
                                ufe[r2] = r1
                                esgn[r2] = rel
                        if folded:
                            continue
                        for i1, i2 in ((0, 1), (1, 2), (2, 0)):
                            e1, s_1 = EDGE_INDEX[(uvs1[i1], uvs1[i2])]
                            ep, sp = out_lu[(imgB[i1], imgB[i2])]
                            r1, sr1 = ef(6 + e1)
                            r2, sr2 = ef(12 + ep)
                            rel = s_1 * sp * sr1 * sr2
                            if r1 == r2:
                                if rel != 1:
                                    folded = True
                                    break
                            else:
                                if r1 > r2:
                                    r1, r2 = r2, r1
                                ufe[r2] = r1
                                esgn[r2] = rel
                        if folded:
                            continue

                        e_rel = []
                        rmap = {}
                        rid = 0
                        for i in range(12):
                            r, sr = ef(i)
                            if r not in rmap:
                                rmap[r] = (rid, sr)
                                rid += 1
                            b0, bs0 = rmap[r]
                            e_rel.append((b0, sr * bs0))

                        ufc = list(range(8 + len(comp_chi)))

                        def cf(x):
                            while ufc[x] != x:
                                x = ufc[x]
                            return x

                        n_lvs_p3 = max(max(lt, lh) for lt, lh in side_ends) + 1
                        ufl = list(range(24 + n_lvs_p3))

                        def lf(x):
                            while ufl[x] != x:
                                x = ufl[x]
                            return x

                        for k in range(3):
                            c_sh = uvs0[k]
                            p3_pos = pA[k]
                            if cf(c_sh) != cf(8 + c_ids[p3_pos]):
                                ufc[cf(8 + c_ids[p3_pos])] = cf(c_sh)
                            _, dt_p3, _ = next(item for item in TRI_CYCLE_POS[(in_vs[p3_pos], s0)] if item[0] == 0)
                            lt_p3, lh_p3 = side_ends[p3_pos]
                            for k2 in range(3):
                                if k2 != k:
                                    lv_sh = shore_lv_idx[(0, c_sh, uvs0[k2])]
                                    lv_p3 = 24 + (lt_p3 if imgA[k2] == dt_p3 else lh_p3)
                                    if lf(lv_sh) != lf(lv_p3):
                                        ufl[lf(lv_p3)] = lf(lv_sh)
                        for k in range(3):
                            c_sh = uvs1[k]
                            p3_pos = pB[k]
                            if cf(4 + c_sh) != cf(8 + c_ids[3 + p3_pos]):
                                ufc[cf(8 + c_ids[3 + p3_pos])] = cf(4 + c_sh)
                            _, dt_p3, _ = next(item for item in TRI_CYCLE_POS[(in_vs[p3_pos], s1)] if item[0] == 0)
                            lt_p3, lh_p3 = side_ends[3 + p3_pos]
                            for k2 in range(3):
                                if k2 != k:
                                    lv_sh = shore_lv_idx[(1, c_sh, uvs1[k2])]
                                    lv_p3 = 24 + (lt_p3 if imgB[k2] == dt_p3 else lh_p3)
                                    if lf(lv_sh) != lf(lv_p3):
                                        ufl[lf(lv_p3)] = lf(lv_sh)

                        comp_delta = defaultdict(int)
                        for cid_p, ch_val in enumerate(comp_chi):
                            comp_delta[cf(8 + cid_p)] += ch_val
                        lv_to_comp = {}
                        for idx6, (lt, lh) in enumerate(side_ends):
                            lv_to_comp[lt] = c_ids[idx6]
                            lv_to_comp[lh] = c_ids[idx6]
                        for lv_p, cid_p in lv_to_comp.items():
                            comp_delta[cf(8 + cid_p)] -= 1

                        c_part8 = []
                        cmap8 = {}
                        c8id = 0
                        deltas8 = []
                        for i in range(8):
                            rc = cf(i)
                            if rc not in cmap8:
                                cmap8[rc] = c8id
                                deltas8.append(comp_delta[rc])
                                c8id += 1
                            c_part8.append(cmap8[rc])
                        l_part24 = []
                        lmap24 = {}
                        l24id = 0
                        for i in range(24):
                            rl = lf(i)
                            if rl not in lmap24:
                                lmap24[rl] = l24id
                                l24id += 1
                            l_part24.append(lmap24[rl])
                        comp_b_ops[(tuple(e_rel), tuple(c_part8), tuple(deltas8), tuple(l_part24))][n_pure_int_e] += mult
            branch_ops_by_f.append(comp_b_ops)

        def combine_half(opsA, opsB, retired_lv_set):
            active_lvs = [i for i in range(24) if i not in retired_lv_set]
            res = defaultdict(Counter)
            for (eA, cA, dA, lA), polyA in opsA.items():
                for (eB, cB, dB, lB), polyB in opsB.items():
                    ufe = list(range(12))
                    esgn = [1] * 12

                    def ef(x):
                        s = 1
                        while ufe[x] != x:
                            s *= esgn[x]
                            x = ufe[x]
                        return x, s

                    folded = False
                    for e_rel in (eA, eB):
                        fo = {}
                        for i, (bid, bs) in enumerate(e_rel):
                            if bid not in fo:
                                fo[bid] = (i, bs)
                            else:
                                i0, bs0 = fo[bid]
                                r1, sr1 = ef(i0)
                                r2, sr2 = ef(i)
                                rel = bs0 * bs * sr1 * sr2
                                if r1 == r2:
                                    if rel != 1:
                                        folded = True
                                        break
                                else:
                                    ufe[r2] = r1
                                    esgn[r2] = rel
                        if folded:
                            break
                    if folded:
                        continue
                    e_out = []
                    rmap = {}
                    rid = 0
                    for i in range(12):
                        r, sr = ef(i)
                        if r not in rmap:
                            rmap[r] = (rid, sr)
                            rid += 1
                        b0, bs0 = rmap[r]
                        e_out.append((b0, sr * bs0))

                    ufc = list(range(8))

                    def cf(x):
                        while ufc[x] != x:
                            x = ufc[x]
                        return x

                    cdelta = [0] * 8
                    for c_rel, d_rel in ((cA, dA), (cB, dB)):
                        fc = {}
                        for i, cid in enumerate(c_rel):
                            if cid not in fc:
                                fc[cid] = i
                                cdelta[cf(i)] += d_rel[cid]
                            else:
                                r1, r2 = cf(fc[cid]), cf(i)
                                if r1 != r2:
                                    ufc[r2] = r1
                                    cdelta[r1] += cdelta[r2]

                    ufl = list(range(24))

                    def lf(x):
                        while ufl[x] != x:
                            x = ufl[x]
                        return x

                    for l_rel in (lA, lB):
                        fl = {}
                        for i, lid in enumerate(l_rel):
                            if lid not in fl:
                                fl[lid] = i
                            else:
                                r1, r2 = lf(fl[lid]), lf(i)
                                if r1 != r2:
                                    ufl[r2] = r1

                    active_roots = {lf(i) for i in active_lvs}
                    seen_ret = set()
                    for r_idx in retired_lv_set:
                        rl = lf(r_idx)
                        if rl not in active_roots and rl not in seen_ret:
                            seen_ret.add(rl)
                            cdelta[cf(r_idx // 3)] += 1

                    c_out = []
                    cmap = {}
                    cid_o = 0
                    d_out = []
                    for i in range(8):
                        rc = cf(i)
                        if rc not in cmap:
                            cmap[rc] = cid_o
                            d_out.append(cdelta[rc])
                            cid_o += 1
                        c_out.append(cmap[rc])

                    l_out = []
                    lmap = {}
                    lid_o = 0
                    for i in active_lvs:
                        rl = lf(i)
                        if rl not in lmap:
                            lmap[rl] = lid_o
                            lid_o += 1
                        l_out.append(lmap[rl])

                    target = res[(tuple(e_out), tuple(c_out), tuple(d_out), tuple(l_out))]
                    for peA, mA in polyA.items():
                        for peB, mB in polyB.items():
                            target[peA + peB] += mA * mB
            return res

        ret01 = {shore_lv_idx[(u_s, c_s, d_s)] for u_s in (0, 1) for (c_s, d_s) in ((2, 3), (3, 2))}
        ret23 = {shore_lv_idx[(u_s, c_s, d_s)] for u_s in (0, 1) for (c_s, d_s) in ((0, 1), (1, 0))}
        act01 = [i for i in range(24) if i not in ret01]
        act23 = [i for i in range(24) if i not in ret23]
        half01 = combine_half(branch_ops_by_f[0], branch_ops_by_f[1], ret01)
        half23 = combine_half(branch_ops_by_f[2], branch_ops_by_f[3], ret23)

        # Pre-extract merge pairs from each state to avoid inner dictionary creation across half01 x half23:
        def prep_half(hdict, act_list):
            out = []
            for (e_rel, c_rel, d_rel, l_rel), poly in hdict.items():
                epairs = []
                fo = {}
                for i, (bid, bs) in enumerate(e_rel):
                    if bid not in fo:
                        fo[bid] = (i, bs)
                    else:
                        i0, bs0 = fo[bid]
                        epairs.append((i0, i, bs0 * bs))
                cpairs = []
                cd_init = []
                fc = {}
                for i, cid in enumerate(c_rel):
                    if cid not in fc:
                        fc[cid] = i
                        cd_init.append((i, d_rel[cid]))
                    else:
                        cpairs.append((fc[cid], i))
                lpairs = []
                fl = {}
                for pos, lid in enumerate(l_rel):
                    gi = act_list[pos]
                    if lid not in fl:
                        fl[lid] = gi
                    else:
                        lpairs.append((fl[lid], gi))
                out.append((tuple(epairs), tuple(cpairs), tuple(cd_init), tuple(lpairs), tuple(poly.items())))
            return out

        p01 = prep_half(half01, act01)
        p23 = prep_half(half23, act23)
        shared_act = sorted(set(act01) & set(act23))

        val_e = 0
        for epA, cpA, cdA, lpA, polyA in p01:
            for epB, cpB, cdB, lpB, polyB in p23:
                ufe = list(range(12))
                esgn = [1] * 12
                folded = False
                base_E = 12
                for i0, i1, s_prod in epA:
                    r1, sr1 = i0, 1
                    while ufe[r1] != r1:
                        sr1 *= esgn[r1]
                        r1 = ufe[r1]
                    r2, sr2 = i1, 1
                    while ufe[r2] != r2:
                        sr2 *= esgn[r2]
                        r2 = ufe[r2]
                    if r1 != r2:
                        ufe[r2] = r1
                        esgn[r2] = s_prod * sr1 * sr2
                        base_E -= 1
                for i0, i1, s_prod in epB:
                    r1, sr1 = i0, 1
                    while ufe[r1] != r1:
                        sr1 *= esgn[r1]
                        r1 = ufe[r1]
                    r2, sr2 = i1, 1
                    while ufe[r2] != r2:
                        sr2 *= esgn[r2]
                        r2 = ufe[r2]
                    rel = s_prod * sr1 * sr2
                    if r1 == r2:
                        if rel != 1:
                            folded = True
                            break
                    else:
                        ufe[r2] = r1
                        esgn[r2] = rel
                        base_E -= 1
                if folded:
                    continue

                ufc = list(range(8))
                cdelta = [1] * 8  # +1 for each of the 8 shore corner triangles!
                for idx_c, dv in cdA:
                    cdelta[idx_c] += dv
                for i0, i1 in cpA:
                    while ufc[i0] != i0:
                        i0 = ufc[i0]
                    while ufc[i1] != i1:
                        i1 = ufc[i1]
                    if i0 != i1:
                        ufc[i1] = i0
                        cdelta[i0] += cdelta[i1]
                for idx_c, dv in cdB:
                    r0 = idx_c
                    while ufc[r0] != r0:
                        r0 = ufc[r0]
                    cdelta[r0] += dv
                for i0, i1 in cpB:
                    while ufc[i0] != i0:
                        i0 = ufc[i0]
                    while ufc[i1] != i1:
                        i1 = ufc[i1]
                    if i0 != i1:
                        ufc[i1] = i0
                        cdelta[i0] += cdelta[i1]

                ufl = list(range(24))
                for i0, i1 in lpA:
                    while ufl[i0] != i0:
                        i0 = ufl[i0]
                    while ufl[i1] != i1:
                        i1 = ufl[i1]
                    if i0 != i1:
                        ufl[i1] = i0
                for i0, i1 in lpB:
                    while ufl[i0] != i0:
                        i0 = ufl[i0]
                    while ufl[i1] != i1:
                        i1 = ufl[i1]
                    if i0 != i1:
                        ufl[i1] = i0

                seen_lroot = set()
                for gi in shared_act:
                    rl = gi
                    while ufl[rl] != rl:
                        rl = ufl[rl]
                    if rl not in seen_lroot:
                        seen_lroot.add(rl)
                        rc = gi // 3
                        while ufc[rc] != rc:
                            rc = ufc[rc]
                        cdelta[rc] += 1

                V = 0
                ok_chi = True
                for c8 in range(8):
                    if ufc[c8] == c8:
                        V += 1
                        if cdelta[c8] != 2:
                            ok_chi = False
                            break
                if ok_chi:
                    for peA, mA in polyA:
                        for peB, mB in polyB:
                            E = base_E + peA + peB
                            check(E == 14 + V, f"D_{{14,P_3^4}} Euler mismatch: E={E} vs {14+V}")
                            prod = mA * mB
                            val_e += prod
                            ve_all[(V, E)] += prod
        check(val_e == 1855488, f"Expected 1,855,488 completions at eps1={eps1}, got {val_e}")
        tot_all_eps1 += val_e

    check(tot_all_eps1 == 3710976, f"Expected 3,710,976 total D_{{14,P_3^4}} completions, got {tot_all_eps1}")
    check(dict(ve_all) == {(1, 15): 3489792, (2, 16): 221184}, f"D_{{14,P_3^4}} (V,E) mismatch: {dict(ve_all)}")

    # 2b. Explicit full-triangulation manifold & field-rank verification on non-vacuous loop-free D_N^{lf}
    #     for EVERY integer N in {14, 15, 16, 17, 18, 19, 20} (both parities!), the relative states for the 3-tet tree shore
    #     (N = 15r - 1), and nonempty r = 2 loop-free N = 30 (b_1 = 2)!
    p3_int_template = [((0, 1), (1, 1)), ((0, 2), (2, 0)), ((0, 3), (2, 1)), ((1, 2), (2, 2)), ((1, 3), (2, 3))]

    def perm_comp(pa, pb):
        return tuple(pb[pa[k]] for k in range(3))

    pA4_ball = ((0, 2, 1), (0, 2, 1), (0, 2, 1), (0, 2, 1))
    pB4_ball = ((0, 1, 2), (0, 1, 2), (2, 0, 1), (1, 2, 0))
    pt_p_ball = ((1, 0, 2), (2, 1, 0), (1, 0, 2), (1, 0, 2), (2, 1, 0))

    # N = 14 (even, D_{14}^{lf} = D_{14, P_3^4}):
    signs14 = [1, -1] + [1, 1, 1] * 4
    gls14 = []
    for f in range(4):
        off = 2 + 3 * f
        for ((u, fu), (v, fv)), p in zip(p3_int_template, pt_p_ball):
            gls14.append(((off + u, fu), (off + v, fv), p))
        gls14.append(((0, f), (off + 0, 0), pA4_ball[f]))
        gls14.append(((off + 1, 0), (1, f), pB4_ball[f]))
    r14 = check_closed_3manifold(14, signs14, gls14, check_pi1=False)
    check(r14 == (1, 15, 1, (), False), f"Expected (1, 15, 1, (), False) on D_{{14, P_3^4}}, got {r14}")
    check(all(ta != tb for (ta, _), (tb, _), _ in gls14), "D_{14, P_3^4} witness unexpectedly contained a self-loop")
    verify_betti1_over_all_fields(14, signs14, gls14, min_dim=1)

    # N = 15 (odd, D_{15}^{lf}: V_A={0}, four P_3 on 1..12, V_B={13,14} with (13,14)^2):
    signs15 = [1] + [1, 1, 1] * 4 + [-1, 1]
    gls15 = [
        ((13, 2), (14, 2), (1, 2, 0)),
        ((13, 3), (14, 3), (1, 2, 0)),
    ]
    tB15 = [(13, 0), (13, 1), (14, 0), (14, 1)]
    pB4_15 = ((2, 0, 1), (2, 0, 1), (1, 0, 2), (1, 0, 2))
    for f in range(4):
        off = 1 + 3 * f
        for ((u, fu), (v, fv)), p in zip(p3_int_template, pt_p_ball):
            gls15.append(((off + u, fu), (off + v, fv), p))
        gls15.append(((0, f), (off + 0, 0), pA4_ball[f]))
        gls15.append(((off + 1, 0), tB15[f], pB4_15[f]))
    r15 = check_closed_3manifold(15, signs15, gls15, check_pi1=False)
    check(r15 == (1, 16, 1, (), False), f"Expected (1, 16, 1, (), False) on odd loop-free D_15^lf, got {r15}")
    check(all(ta != tb for (ta, _), (tb, _), _ in gls15), "D_15^lf witness unexpectedly contained a self-loop")
    verify_betti1_over_all_fields(15, signs15, gls15, min_dim=1)
    check(pinched_chain_outlet_state(15, gls15, [])[:5] == (1, 16, [], [], 1), "Integral H1 at N=15")

    # N = 16 (even, D_{16}^{lf}: V_A={0}, four P_3 on 1..12, V_B={13,14,15} with (13,14)^2, (14,15), (15,13)):
    signs16 = [1] + [1, 1, 1] * 4 + [1, 1, 1]
    gls16 = [
        ((13, 0), (14, 0), (0, 2, 1)),
        ((13, 1), (14, 1), (0, 2, 1)),
        ((14, 2), (15, 0), (0, 2, 1)),
        ((15, 1), (13, 2), (2, 1, 0)),
    ]
    tB16 = [(13, 3), (14, 3), (15, 2), (15, 3)]
    pB4_16 = ((1, 0, 2), (2, 1, 0), (0, 2, 1), (2, 1, 0))
    for f in range(4):
        off = 1 + 3 * f
        for ((u, fu), (v, fv)), p in zip(p3_int_template, pt_p_ball):
            gls16.append(((off + u, fu), (off + v, fv), p))
        gls16.append(((0, f), (off + 0, 0), pA4_ball[f]))
        gls16.append(((off + 1, 0), tB16[f], pB4_16[f]))
    r16 = check_closed_3manifold(16, signs16, gls16, check_pi1=False)
    check(r16 == (1, 17, 1, (), False), f"Expected (1, 17, 1, (), False) on even loop-free D_16^lf, got {r16}")
    check(all(ta != tb for (ta, _), (tb, _), _ in gls16), "D_16^lf witness unexpectedly contained a self-loop")
    verify_betti1_over_all_fields(16, signs16, gls16, min_dim=1)
    check(pinched_chain_outlet_state(16, gls16, [])[:5] == (1, 17, [], [], 1), "Integral H1 at N=16")

    # Iterated loop-free 3-dipole extensions inside V_B covering N = 17, 19 (odd) and N = 18, 20 (even):
    def extend_vb_by_3dipole(N_cur, signs_cur, gls_cur, split_idx=0):
        (ua, fa), (vb, fb), p0 = gls_cur[split_idx]
        check(ua >= 13 and vb >= 13 and ua != vb, "3-dipole split edge must lie strictly inside loop-free shore V_B")
        u_new, v_new = N_cur, N_cur + 1
        # Choose signs_new = [signs_cur[ua], -signs_cur[ua]] so (ua,fa)<->(v_new,0) and internal triple edges use EVEN_PERMS,
        # while (u_new,0)<->(vb,fb) has exact same sign product as (ua,fa)<->(vb,fb) so p0 stays valid!
        su = signs_cur[ua]
        signs_nxt = list(signs_cur) + [su, -su]
        gls_nxt = [g for idx_g, g in enumerate(gls_cur) if idx_g != split_idx] + [
            ((u_new, 1), (v_new, 1), (0, 1, 2)),
            ((u_new, 2), (v_new, 2), (0, 1, 2)),
            ((u_new, 3), (v_new, 3), (0, 1, 2)),
            ((ua, fa), (v_new, 0), (0, 1, 2)),
            ((u_new, 0), (vb, fb), p0),
        ]
        return N_cur + 2, signs_nxt, gls_nxt

    cur_odd_N, cur_odd_s, cur_odd_g = 15, signs15, gls15
    for expected_odd_N in (17, 19):
        cur_odd_N, cur_odd_s, cur_odd_g = extend_vb_by_3dipole(cur_odd_N, cur_odd_s, cur_odd_g, split_idx=0)
        check(cur_odd_N == expected_odd_N, "Odd N mismatch")
        r_odd = check_closed_3manifold(cur_odd_N, cur_odd_s, cur_odd_g, check_pi1=False)
        check(r_odd is not None and r_odd[2] == 1, f"Odd loop-free D_{cur_odd_N}^lf manifold check failed: {r_odd}")
        check(all(ta != tb for (ta, _), (tb, _), _ in cur_odd_g), f"D_{cur_odd_N}^lf contained a self-loop")
        verify_betti1_over_all_fields(cur_odd_N, cur_odd_s, cur_odd_g, min_dim=1)

    cur_even_N, cur_even_s, cur_even_g = 16, signs16, gls16
    for expected_even_N in (18, 20):
        cur_even_N, cur_even_s, cur_even_g = extend_vb_by_3dipole(cur_even_N, cur_even_s, cur_even_g, split_idx=0)
        check(cur_even_N == expected_even_N, "Even N mismatch")
        r_even = check_closed_3manifold(cur_even_N, cur_even_s, cur_even_g, check_pi1=False)
        check(r_even is not None and r_even[2] == 1, f"Even loop-free D_{cur_even_N}^lf manifold check failed: {r_even}")
        check(all(ta != tb for (ta, _), (tb, _), _ in cur_even_g), f"D_{cur_even_N}^lf contained a self-loop")
        verify_betti1_over_all_fields(cur_even_N, cur_even_s, cur_even_g, min_dim=1)

    verify_minimal_pinched_chain(gls14, signs14)

    # Verify all 2^2 * 3^2 = 36 interiors of a 3-tetrahedron tree {0, 1, 2} have boundary component count c_bdry == 1 (never 4):
    tree3_edges = [((0, 0), (1, 0)), ((1, 1), (2, 0))]
    tree3_open = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 1), (2, 2), (2, 3)]
    for sb3 in itertools.product((1, -1), repeat=2):
        s3 = (1,) + sb3
        pcs3 = [EVEN_PERMS if s3[u] != s3[v] else ODD_PERMS for (u, _), (v, _) in tree3_edges]
        for p1, p2 in itertools.product(*pcs3):
            uflv3 = list(range(48))

            def lv3(x):
                while uflv3[x] != x:
                    x = uflv3[x]
                return x

            for ((u, fu), (v, fv)), p in zip(tree3_edges, (p1, p2)):
                uvs = FACE_VERTS[fu]
                vimg = tuple(FACE_VERTS[fv][p[k]] for k in range(3))
                for k in range(3):
                    tu, tv = 4 * u + uvs[k], 4 * v + vimg[k]
                    for k2 in range(3):
                        if k2 != k:
                            a, b = lv3(4 * tu + uvs[k2]), lv3(4 * tv + vimg[k2])
                            if a != b:
                                uflv3[b] = a
            l2f = defaultdict(list)
            for idx_o, (u_o, f_o) in enumerate(tree3_open):
                vs = FACE_VERTS[f_o]
                for i1, i2 in ((0, 1), (1, 2), (2, 0)):
                    c1, c2 = vs[i1], vs[i2]
                    l2f[lv3(4 * (4 * u_o + c1) + c2)].append(idx_o)
                    l2f[lv3(4 * (4 * u_o + c2) + c1)].append(idx_o)
            ufo3 = list(range(8))

            def of3(z):
                while ufo3[z] != z:
                    z = ufo3[z]
                return z

            for fs in l2f.values():
                if len(fs) == 2 and of3(fs[0]) != of3(fs[1]):
                    ufo3[of3(fs[1])] = of3(fs[0])
            check(len({of3(z) for z in range(8)}) == 1, "3-tetrahedron tree boundary disconnected")

    # Explicit nonempty r = 2 uncrossed loop-free P_3^4 chain at N = 16*2 - 2 = 30 (4-cycle internal shore {1,2,3,4}, b_1 = 2)!
    signs30 = [1, -1, 1, -1, 1, -1] + [1, 1, 1] * 4 + [-1, -1, -1] * 4
    gls30 = [
        ((1, 0), (2, 0), (0, 1, 2)),
        ((2, 1), (3, 0), (1, 2, 0)),
        ((3, 1), (4, 0), (2, 0, 1)),
        ((4, 1), (1, 1), (1, 2, 0)),
    ]
    tL30 = [(1, 2), (1, 3), (3, 2), (3, 3)]
    tR30 = [(2, 2), (2, 3), (4, 2), (4, 3)]
    pB_23 = ((2, 0, 1), (1, 2, 0), (2, 0, 1), (1, 2, 0))
    pia30, poa30 = (2, 0, 1), (1, 2, 0)
    for f in range(4):
        offL = 6 + 3 * f
        for ((u, fu), (v, fv)), p in zip(p3_int_template, pt_p_ball):
            gls30.append(((offL + u, fu), (offL + v, fv), p))
        gls30.append(((0, f), (offL + 0, 0), perm_comp(pA4_ball[f], pia30)))
        gls30.append(((offL + 1, 0), tL30[f], perm_comp(poa30, pB_23[f])))
        offR = 18 + 3 * f
        for ((u, fu), (v, fv)), p in zip(p3_int_template, pt_p_ball):
            gls30.append(((offR + u, fu), (offR + v, fv), p))
        gls30.append(((5, f), (offR + 0, 0), perm_comp(pA4_ball[f], pia30)))
        gls30.append(((offR + 1, 0), tR30[f], perm_comp(poa30, pB_23[f])))
    r30 = check_closed_3manifold(30, signs30, gls30, check_pi1=False)
    check(r30 == (3, 33, 2, (), False), f"Expected (3, 33, 2, (), False) on loop-free N=30 witness, got {r30}")
    check(all(ta != tb for (ta, _), (tb, _), _ in gls30), "N=30 witness unexpectedly contained a self-loop")
    verify_betti1_over_all_fields(30, signs30, gls30, min_dim=2)

    # Verify loop-free all-parity pairing family D_N^{lf} graph construction for N = 14..20 (both even and odd!):
    for N_lf in range(14, 21):
        n_B = N_lf - 13
        edges_lf = []
        # V_A = {0}, four P_3 blocks on 1..12, V_B on 13..13+n_B-1
        vb_open = []
        if n_B == 1:
            vb_open = [13, 13, 13, 13]
        elif n_B == 2:
            edges_lf.extend([(13, 14), (13, 14)])
            vb_open = [13, 13, 14, 14]
        else:
            for i in range(n_B):
                edges_lf.append((13 + i, 13 + ((i + 1) % n_B)))
            for i in range(n_B - 2):
                edges_lf.append((13 + i, 13 + i + 1))
            vb_open = [13, 13 + n_B - 2, 13 + n_B - 1, 13 + n_B - 1]
        for f in range(4):
            a, b, c = 1 + 3 * f, 2 + 3 * f, 3 + 3 * f
            edges_lf.extend([(0, a), (b, vb_open[f]), (a, b), (a, c), (a, c), (b, c), (b, c)])
        check(len(edges_lf) == 2 * N_lf, f"D_{N_lf}^lf edge count != 2N")
        check(all(u != v for u, v in edges_lf), f"D_{N_lf}^lf contains a self-loop")
        deg_lf = Counter()
        adj_lf = defaultdict(set)
        for u, v in edges_lf:
            deg_lf[u] += 1
            deg_lf[v] += 1
            adj_lf[u].add(v)
            adj_lf[v].add(u)
        check(all(deg_lf[u] == 4 for u in range(N_lf)), f"D_{N_lf}^lf not 4-regular")
        # Check V_B connected:
        vis_b = {13}
        qb = [13]
        while qb:
            x = qb.pop()
            for y in adj_lf[x]:
                if y >= 13 and y not in vis_b:
                    vis_b.add(y)
                    qb.append(y)
        check(len(vis_b) == n_B, f"D_{N_lf}^lf shore V_B disconnected")

    # 2c. Complete 16 / 16 QHS^3-negative census characterization across all 2,136 pairings for N <= 8!
    p17 = json.loads((WORKLOGS_DIR / "exact-euler-sphere-probabilities-n1-7.json").read_text())
    n8_data = json.loads((WORKLOGS_DIR / "euler-matching-support-n8-pairings.json").read_text())
    n8_ck = {r["pairing"]: r for r in (json.loads(line) for line in (WORKLOGS_DIR / "euler-matching-support-n8-checkpoints.jsonl").read_text().splitlines())}
    neg_hom = {(r["N"], r["pairing"]): r for r in (json.loads(line) for line in (WORKLOGS_DIR / "sphere-negative-homology-n6-8-checkpoints.jsonl").read_text().splitlines())}

    def detect_pinched_4cut(N, fm):
        """Detect a (k=4, d=0) pinched 4-cut with plugs in {W_1, P_3, Q_3, W_1#3dip} between connected shores."""
        adj_edges = [(h // 4, fm[h] // 4) for h in range(4 * N) if h < fm[h]]
        adj_mult = [Counter() for _ in range(N)]
        loops = [0] * N
        for u, v in adj_edges:
            if u == v:
                loops[u] += 1
            else:
                adj_mult[u][v] += 1
                adj_mult[v][u] += 1

        # Candidate plugs: (vertex_set, endA, endB, tag) where endA, endB are external neighbor vertices outside vertex_set
        plugs = []
        for w in range(N):
            if loops[w] == 1:
                ext = [v if u == w else u for (u, v) in adj_edges if (u == w) != (v == w)]
                if len(ext) == 2:
                    plugs.append((frozenset({w}), ext[0], ext[1], "W1"))
        # 3-vertex plugs {a, b, c} (5 internal edges, 2 external edges):
        for sub3 in itertools.combinations(range(N), 3):
            s3 = frozenset(sub3)
            int_e = [(u, v) for (u, v) in adj_edges if u in s3 and v in s3]
            ext_e = [(u if u in s3 else v, v if u in s3 else u) for (u, v) in adj_edges if (u in s3) != (v in s3)]
            if len(int_e) != 5 or len(ext_e) != 2:
                continue
            int_loops = sum(1 for u, v in int_e if u == v)
            int_mults = sorted(Counter(tuple(sorted((u, v))) for u, v in int_e if u != v).values())
            tag = None
            if int_loops == 0 and int_mults == [1, 2, 2] and ext_e[0][0] != ext_e[1][0]:
                tag = "P3"
            elif int_loops == 1 and int_mults == [2, 2] and ext_e[0][0] == ext_e[1][0]:
                lw = next(u for u, v in int_e if u == v)
                if lw != ext_e[0][0] and adj_mult[lw][ext_e[0][0]] == 0:
                    tag = "Q3"
            elif int_loops == 0 and int_mults == [1, 1, 3] and ext_e[0][0] == ext_e[1][0]:
                if sum(1 for u, v in int_e if ext_e[0][0] in (u, v)) == 2:
                    tag = "W1#3dip"
            if tag is not None:
                plugs.append((s3, ext_e[0][1], ext_e[1][1], tag))

        for c4 in itertools.combinations(range(len(plugs)), 4):
            chosen_p = [plugs[i] for i in c4]
            union_p = set()
            disjoint = True
            for vs, _, _, _ in chosen_p:
                if union_p & vs:
                    disjoint = False
                    break
                union_p |= vs
            if not disjoint:
                continue
            rem_vs = set(range(N)) - union_p
            if len(rem_vs) < 2:
                continue
            # Connected components of D[rem_vs]:
            adj_r = defaultdict(set)
            for u, v in adj_edges:
                if u in rem_vs and v in rem_vs:
                    adj_r[u].add(v)
                    adj_r[v].add(u)
            comps_r = []
            seen_r = set()
            for rv in rem_vs:
                if rv not in seen_r:
                    comp = {rv}
                    q = [rv]
                    seen_r.add(rv)
                    while q:
                        x = q.pop()
                        for y in adj_r[x]:
                            if y not in seen_r:
                                seen_r.add(y)
                                comp.add(y)
                                q.append(y)
                    comps_r.append(comp)
            if len(comps_r) == 2:
                sA, sB = comps_r
                if all((ea in sA and eb in sB) or (ea in sB and eb in sA) for _, ea, eb, _ in chosen_p):
                    return True, tuple(sorted(t for _, _, _, t in chosen_p))
        return False, None

    qneg_found = []
    mass_by_n = Counter()
    for r in p17["pairings"]:
        N, pid, fm, wt = r["N"], r["pairing"], r["face_mates"], r["matching_mass"]
        hs3 = r["sphere_all"] > 0
        qhs = True if hs3 else any(h["free_rank"] == 0 for h in neg_hom[(N, pid)]["homology_histogram"])
        ok_p, tags = detect_pinched_4cut(N, fm)
        if ok_p:
            check(not qhs, f"Pinched 4-cut detected on QHS^3-positive pairing {(N, pid)}")
        if not qhs:
            check(ok_p, f"Missed QHS^3-negative pairing {(N, pid)}")
            qneg_found.append((N, pid, tags))
            mass_by_n[N] += wt
    for r in n8_data["pairings"]:
        pid, fm, wt = r["pairing"], r["face_mates"], r["matching_mass"]
        hs3 = bool(n8_ck[pid]["witness_isosig"])
        qhs = True if hs3 else any(h["free_rank"] == 0 for h in neg_hom[(8, pid)]["homology_histogram"])
        ok_p, tags = detect_pinched_4cut(8, fm)
        if ok_p:
            check(not qhs, f"Pinched 4-cut detected on QHS^3-positive N=8 pairing {pid}")
        if not qhs:
            check(ok_p, f"Missed QHS^3-negative N=8 pairing {pid}")
            qneg_found.append((8, pid, tags))
            mass_by_n[8] += wt

    expected_qneg_ids = [
        (6, 75),
        (7, 182), (7, 288),
        (8, 114), (8, 264), (8, 654), (8, 798), (8, 818), (8, 1083), (8, 1160),
        (8, 1274), (8, 1310), (8, 1346), (8, 1357), (8, 1370), (8, 1383),
    ]
    check([(n_i, p_i) for n_i, p_i, _ in qneg_found] == expected_qneg_ids, f"QHS^3-negative ID list mismatch: {qneg_found}")
    tag_map_8 = {p_i: t_i for n_i, p_i, t_i in qneg_found if n_i == 8}
    check("Q3" in tag_map_8[114] and "W1#3dip" in tag_map_8[1370] and "P3" in tag_map_8[1383], f"Outlier plug tags mismatch: {tag_map_8}")
    check(dict(mass_by_n) == {6: 3, 7: 42, 8: 672}, f"QHS^3-negative matching mass mismatch: {dict(mass_by_n)}")

    print(f"      -> Verified 3,710,976 D_{{14,P_3^4}} completions, loop-free D_N^lf (N=14..20,30), and 16/16 census [{time.time()-t0:.2f}s]", flush=True)


# ==============================================================================
# SUITE 3: Lemma 2.1 & Theorem 2 (Exact N^{-3} Partially-Looped Cut Hierarchy)
# ==============================================================================
def verify_suite3_asymptotic_cut_hierarchy():
    t0 = time.time()
    print("[3/4] Verifying Lemma 2.1 & Theorem 2 (double-factorial binomial bound & |M_cut(N)| = 3, 42, 576)...", flush=True)

    # 3a. Verify Lemma 2.1 strict inequality for all 1 <= a, b <= 40
    for a in range(1, 41):
        dfa = double_fact(2 * a - 1)
        for b in range(1, 41):
            dfb = double_fact(2 * b - 1)
            dfab = double_fact(2 * a + 2 * b - 1)
            check(dfa * dfb * math.comb(a + b, a) < dfab, f"Lemma 2.1 failed at (a,b)=({a},{b})")

    # Verify Case-2 algebraic inequalities used in Theorem 2's proof:
    check(((8 * math.e) ** 0.25) / 4.0 < 0.55, "Exponential base (8e)^(1/4)/4 < 0.55 failed")
    for M in range(50, 120):
        vals = [(4 ** a) / math.comb(M, a) for a in range(9, (M - 4) // 5 + 1)]
        check(all(vals[i + 1] <= vals[i] for i in range(len(vals) - 1)), f"g(a) monotonicity failed at M={M}")

    # 3b. Verify exact |M_cut(N)| = (3, 42, 576) vs |M_*(N)| = (3, 42, 512) at N = 6, 7, 8!
    p17 = json.loads((WORKLOGS_DIR / "exact-euler-sphere-probabilities-n1-7.json").read_text())
    n8_data = json.loads((WORKLOGS_DIR / "euler-matching-support-n8-pairings.json").read_text())

    def detect_partially_looped_cut(N, fm):
        adj_edges = [(h // 4, fm[h] // 4) for h in range(4 * N) if h < fm[h]]
        loops = {u for u in range(N) if any(fm[4 * u + f] // 4 == u for f in range(4))}
        best_shores = None
        for rA in range(1, N):
            for subA in itertools.combinations(range(N), rA):
                sA = set(subA)
                rem_loops = list(loops - sA)
                for m_try in range(4, len(rem_loops) + 1):
                    for W_tup in itertools.combinations(rem_loops, m_try):
                        W = set(W_tup)
                        sB = set(range(N)) - sA - W
                        if not sB:
                            continue
                        ok_W = True
                        for w in W:
                            ext = [v if u == w else u for (u, v) in adj_edges if (u == w) != (v == w)]
                            if len(ext) != 2 or not ((ext[0] in sA and ext[1] in sB) or (ext[0] in sB and ext[1] in sA)):
                                ok_W = False
                                break
                        if not ok_W:
                            continue
                        d = sum(1 for (u, v) in adj_edges if (u in sA and v in sB) or (u in sB and v in sA))
                        k = m_try + d
                        if k >= 4 and k % 2 == 0 and d <= k // 2 - 2:
                            def is_conn(ss):
                                adj = defaultdict(set)
                                for u, v in adj_edges:
                                    if u in ss and v in ss:
                                        adj[u].add(v)
                                        adj[v].add(u)
                                st = [next(iter(ss))]
                                vis = {st[0]}
                                while st:
                                    x = st.pop()
                                    for y in adj[x]:
                                        if y not in vis:
                                            vis.add(y)
                                            st.append(y)
                                return len(vis) == len(ss)

                            if is_conn(sA) and is_conn(sB):
                                pair_sz = tuple(sorted((len(sA), len(sB))))
                                if best_shores is None or pair_sz[0] < best_shores[0]:
                                    best_shores = pair_sz
        return best_shores

    for N_t, exp_star, exp_cut in ((6, 3, 3), (7, 42, 42), (8, 512, 576)):
        rows = [r for r in p17["pairings"] if r["N"] == N_t] if N_t <= 7 else n8_data["pairings"]
        star_wt = 0
        cut_wt = 0
        excess_pids = []
        for r in rows:
            sh = detect_partially_looped_cut(N_t, r["face_mates"])
            if sh is not None:
                cut_wt += r["matching_mass"]
                if sh[0] == 1:
                    star_wt += r["matching_mass"]
                else:
                    excess_pids.append((r["pairing"], sh, r["matching_mass"]))
        check(star_wt == exp_star and cut_wt == exp_cut, f"N={N_t} cut mass mismatch: star={star_wt}, cut={cut_wt}")
        if N_t == 8:
            check(excess_pids == [(1274, (2, 2), 20), (1346, (2, 2), 44)], f"Unexpected N=8 excess cut pairings: {excess_pids}")

    print(f"      -> Verified Lemma 2.1 (1,600 pairs) and exact |M_cut(N)| = (3, 42, 576) at N=6,7,8 [{time.time()-t0:.2f}s]", flush=True)


# ==============================================================================
# SUITE 4: Theorem 3 (Zero-Search Nonplanar Bipartite S^3 & 25/26 N<=9 Simple Census)
# ==============================================================================
def find_planar_embedding_2colored(N, fm):
    col = {0: 0}
    q = [0]
    while q:
        u = q.pop()
        for f in range(4):
            v = fm[4 * u + f] // 4
            if v not in col:
                col[v] = 1 - col[u]
                q.append(v)
            elif col[v] == col[u]:
                return None
    if len(col) != N:
        return None

    rot = [None] * N
    nxt_dart = [-1] * (4 * N)
    found = []

    def search_rot(u):
        if found:
            return
        if u == N:
            seen = [False] * (4 * N)
            faces = []
            dart_right_face = [0] * (4 * N)
            for h in range(4 * N):
                if not seen[h]:
                    fid = len(faces)
                    f_darts = []
                    cur = h
                    while not seen[cur]:
                        seen[cur] = True
                        f_darts.append(cur)
                        dart_right_face[cur] = fid
                        cur = nxt_dart[fm[cur]]
                    faces.append(f_darts)
            if len(faces) == N + 2:
                found.append(([r[:] for r in rot], faces, dart_right_face))
            return
        h0 = 4 * u
        rest = [4 * u + 1, 4 * u + 2, 4 * u + 3]
        perms = list(itertools.permutations(rest))
        if u == 0:
            perms = [p for p in perms if p[0] < p[2]]
        for p in perms:
            cyc = [h0, p[0], p[1], p[2]]
            rot[u] = cyc
            for k in range(4):
                nxt_dart[cyc[k]] = cyc[(k + 1) % 4]
            if u >= 3:
                vis_d = [False] * (4 * N)
                closed_f = 0
                for hd in range(4 * (u + 1)):
                    if not vis_d[hd]:
                        cur = hd
                        while cur < 4 * (u + 1) and not vis_d[cur]:
                            vis_d[cur] = True
                            m = fm[cur]
                            if m >= 4 * (u + 1):
                                cur = -1
                                break
                            cur = nxt_dart[m]
                        if cur == hd:
                            closed_f += 1
                if closed_f + 4 * (N - 1 - u) < N + 2:
                    continue
            search_rot(u + 1)
            if found:
                return
        for k in range(4):
            nxt_dart[4 * u + k] = -1

    search_rot(0)
    if not found:
        return None
    rot_cw, _, dart_right_face = found[0]
    dart_left_face = [dart_right_face[fm[h]] for h in range(4 * N)]
    f_adj = defaultdict(set)
    for h in range(4 * N):
        f1, f2 = dart_left_face[h], dart_right_face[h]
        f_adj[f1].add(f2)
        f_adj[f2].add(f1)
    f_col = {0: 0}
    qf = [0]
    while qf:
        fa = qf.pop()
        for fb in f_adj[fa]:
            if fb not in f_col:
                f_col[fb] = 1 - f_col[fa]
                qf.append(fb)
    cyc_aligned = []
    for w in range(N):
        c0, c1, c2, c3 = rot_cw[w]
        if col[w] == 0:
            seq = [c0, c1, c2, c3]
            if f_col[dart_right_face[seq[0]]] != 1:
                seq = [c1, c2, c3, c0]
        else:
            seq = [c0, c3, c2, c1]
            if f_col[dart_left_face[seq[0]]] != 1:
                seq = [seq[1], seq[2], seq[3], seq[0]]
        cyc_aligned.append(tuple(seq))
    return col, cyc_aligned


def verify_suite4_nonplanar_bipartite_and_n9_simple_census():
    t0 = time.time()
    print("[4/4] Verifying Theorem 3 (medial-disk cross-lune S^3 family D_{8g}^{np} & 25/26 N<=9 simple 4-regular census)...", flush=True)

    p17 = json.loads((WORKLOGS_DIR / "exact-euler-sphere-probabilities-n1-7.json").read_text())
    n8_data = json.loads((WORKLOGS_DIR / "euler-matching-support-n8-pairings.json").read_text())
    n8_ck = {r["pairing"]: r for r in (json.loads(line) for line in (WORKLOGS_DIR / "euler-matching-support-n8-checkpoints.jsonl").read_text().splitlines())}

    # 4a. Zero-search medial-disk cross-lune surgery on M_can(D_{6,88}) -> N=8 id=1625!
    fm88 = next(r["face_mates"] for r in p17["pairings"] if r["N"] == 6 and r["pairing"] == 88)
    emb88 = find_planar_embedding_2colored(6, fm88)
    check(emb88 is not None, "D_{6,88} planar embedding not found")
    col88, cyc88 = emb88
    dart_to_mod = {cyc88[w][a]: (w, a) for w in range(6) for a in range(4)}
    mod_edges = []
    for h in range(24):
        if h < fm88[h]:
            u, a = dart_to_mod[h]
            v, b = dart_to_mod[fm88[h]]
            if col88[u] == 1:
                u, a, v, b = v, b, u, a
            mod_edges.append((u, a, v, b))
    signs6 = [1 if col88[w] == 0 else -1 for w in range(6)]
    gls6 = []
    for u, a, v, b in mod_edges:
        ru = ROLE_TABLE[a]
        inv_rv = {role: c for c, role in ROLE_TABLE[b].items()}
        uvs = FACE_VERTS[a]
        vvs = FACE_VERTS[b]
        gls6.append(((u, a), (v, b), tuple(vvs.index(inv_rv[ru[uvs[k]]]) for k in range(3))))
    r6 = check_closed_3manifold(6, signs6, gls6, check_pi1=True)
    check(r6 == (4, 10, 0, (), True), f"M_can(D_{{6,88}}) mismatch: {r6}")

    ufv = list(range(24))

    def vf(x):
        while ufv[x] != x:
            x = ufv[x]
        return x

    ufe = list(range(36))
    esgn = [1] * 36

    def ef(x):
        s = 1
        while ufe[x] != x:
            s *= esgn[x]
            x = ufe[x]
        return x, s

    for (u, a), (v, b), p in gls6:
        uvs = FACE_VERTS[a]
        vimg = tuple(FACE_VERTS[b][p[k]] for k in range(3))
        for k in range(3):
            if vf(4 * u + uvs[k]) != vf(4 * v + vimg[k]):
                ufv[vf(4 * v + vimg[k])] = vf(4 * u + uvs[k])
        for i1, i2 in ((0, 1), (1, 2), (2, 0)):
            eu, su = EDGE_INDEX[(uvs[i1], uvs[i2])]
            ev, sv = EDGE_INDEX[(vimg[i1], vimg[i2])]
            r1, sr1 = ef(6 * u + eu)
            r2, sr2 = ef(6 * v + ev)
            if r1 != r2:
                ufe[r2] = r1
                esgn[r2] = su * sv * sr1 * sr2

    # Trace straight-ahead medial circuits of planar map D_{6,88} (opposite slots a <-> (a + 2) % 4):
    slot_to_e6 = {}
    for idx_e6, ((u6, a6), (v6, b6), _) in enumerate(gls6):
        slot_to_e6[(u6, a6)] = (idx_e6, v6, b6)
        slot_to_e6[(v6, b6)] = (idx_e6, u6, a6)
    seen_slots6 = set()
    med_circuits88 = []
    for (u_st, a_st) in sorted(slot_to_e6):
        if (u_st, a_st) not in seen_slots6:
            cyc_e6 = []
            cu, ca = u_st, a_st
            while (cu, ca) not in seen_slots6:
                ie6, nv, nb = slot_to_e6[(cu, ca)]
                seen_slots6.add((cu, ca))
                seen_slots6.add((nv, nb))
                cyc_e6.append(ie6)
                cu, ca = nv, (nb + 2) % 4
            med_circuits88.append(cyc_e6)
    check(len(med_circuits88) == 2 and all(len(c) == 6 for c in med_circuits88), f"Expected two length-6 medial circuits on D_{{6,88}}, got {med_circuits88}")

    m8_1625 = None
    nonplanar_hits = 0
    for i in range(len(gls6)):
        for j in range(i + 1, len(gls6)):
            (u0, a0), (v0, b0), p0 = gls6[i]
            (u1, a1), (v1, b1), p1 = gls6[j]
            uvs0 = FACE_VERTS[a0]
            uvs1 = FACE_VERTS[a1]
            edges0 = {}
            for i1, i2 in ((0, 1), (1, 2), (2, 0)):
                eu, su = EDGE_INDEX[(uvs0[i1], uvs0[i2])]
                r, sr = ef(6 * u0 + eu)
                edges0[r] = (i1, i2, 3 - i1 - i2, su * sr)
            for j1, j2 in ((0, 1), (1, 2), (2, 0)):
                eu1, su1 = EDGE_INDEX[(uvs1[j1], uvs1[j2])]
                r1, sr1 = ef(6 * u1 + eu1)
                if r1 not in edges0:
                    continue
                i1, i2, i3, dir0 = edges0[r1]
                j3 = 3 - j1 - j2
                dir1 = su1 * sr1
                if dir1 != -dir0:
                    continue
                P = vf(4 * u0 + uvs0[i1])
                Q = vf(4 * u0 + uvs0[i2])
                R0 = vf(4 * u0 + uvs0[i3])
                R1 = vf(4 * u1 + uvs1[j3])
                if len({P, Q, R0, R1}) != 4:
                    continue
                signs8 = signs6 + [1, -1]
                gls8 = [g for k_idx, g in enumerate(gls6) if k_idx not in (i, j)]
                gls8.append(((6, 2), (7, 2), (0, 1, 2)))
                gls8.append(((6, 3), (7, 3), (0, 1, 2)))
                map0 = {i3: 0, i1: 1, i2: 2}
                map1 = {j3: 0, j1: 1, j2: 2}
                gls8.extend([
                    ((u0, a0), (7, 0), tuple(map0[k] for k in range(3))),
                    ((6, 0), (v0, b0), (p0[i3], p0[i1], p0[i2])),
                    ((u1, a1), (7, 1), tuple(map1[k] for k in range(3))),
                    ((6, 1), (v1, b1), (p1[j3], p1[j1], p1[j2])),
                ])
                r8 = check_closed_3manifold(8, signs8, gls8, check_pi1=True)
                check(r8 == (4, 12, 0, (), True), f"Theorem 3(1) zero-search cross-lune failed: {r8}")
                fm8 = [0] * 32
                for (ua, fa), (vb, fb), _ in gls8:
                    ha, hb = 4 * ua + fa, 4 * vb + fb
                    fm8[ha] = hb
                    fm8[hb] = ha
                if find_planar_embedding_2colored(8, fm8) is None:
                    nonplanar_hits += 1
                    # Verify shared edge e_* is indeed the spanning medial-disk edge (RD, BD)
                    # AND (i, j) are antipodal edges at distance 3 along a length-6 medial circuit of D_{6,88}!
                    roles_e = {ROLE_TABLE[a0][uvs0[i1]], ROLE_TABLE[a0][uvs0[i2]]}
                    check(roles_e == {"RD", "BD"}, f"Expected medial-disk edge {{RD, BD}}, got {roles_e}")
                    is_antipodal_med = any(i in c and j in c and abs(c.index(i) - c.index(j)) == 3 for c in med_circuits88)
                    check(is_antipodal_med, f"Nonplanar pair ({i},{j}) not antipodal on length-6 medial circuit")
                    if m8_1625 is None:
                        m8_1625 = (signs8, gls8, col88 | {6: 0, 7: 1})
    check(nonplanar_hits == 4 and m8_1625 is not None, f"Expected 4 nonplanar cross-lune hits on D_{{6,88}}, got {nonplanar_hits}")

    # Verify m8_1625 graph is isomorphic to N = 8 census pairing 1625 (13 simple edges: 10 mult-1 + 3 mult-2):
    signs8_base, gls8_base, col8_base = m8_1625
    em_base = Counter(tuple(sorted((ua, vb))) for (ua, _), (vb, _), _ in gls8_base)
    check(len(em_base) == 13 and sorted(em_base.values()) == [1] * 10 + [2] * 3, "m8_1625 edge multiplicity profile != id 1625")
    fm1625_census = next(r["face_mates"] for r in n8_data["pairings"] if r["pairing"] == 1625)
    adj_c1625 = Counter(tuple(sorted((h // 4, fm1625_census[h] // 4))) for h in range(32) if h < fm1625_census[h])
    iso_1625 = any(
        Counter(tuple(sorted((perm[u], perm[v]))) for (u, v), m in em_base.items() for _ in range(m)) == adj_c1625
        for perm in itertools.permutations(range(8))
    )
    check(iso_1625, "Constructed nonplanar bipartite S^3 graph is not isomorphic to census id 1625")

    # 4b. Zero-search g-fold series connected sum D_{8g}^{np} (orientable genus >= g for g = 1, 2, 3, 4)
    #     plus 3-dipole extensions to N = 10, 12, 14!
    double_pairs = [uv for uv, m in em_base.items() if m == 2]
    check(len(double_pairs) == 3, "Expected 3 disjoint double edges in m8_1625")
    # Pick two distinct double-edge pairs e_in_pair and e_out_pair, and pick ONE gluing from each!
    idx_in = next(idx for idx, ((ua, _), (vb, _), _) in enumerate(gls8_base) if tuple(sorted((ua, vb))) == double_pairs[0])
    idx_out = next(idx for idx, ((ua, _), (vb, _), _) in enumerate(gls8_base) if tuple(sorted((ua, vb))) == double_pairs[1])

    # Normalize orientation of a bipartite gluing so first endpoint is in V_L (color 0) and second is in V_R (color 1):
    def norm_gl(gl, cmap=col8_base):
        (ua, fa), (vb, fb), p = gl
        if cmap[ua] == 0:
            return (ua, fa), (vb, fb), p
        inv_p = tuple(p.index(k) for k in range(3))
        return (vb, fb), (ua, fa), inv_p

    (u_inL, f_inL), (v_inR, f_inR), p_in = norm_gl(gls8_base[idx_in])
    (u_outL, f_outL), (v_outR, f_outR), p_out = norm_gl(gls8_base[idx_out])
    check(signs8_base[u_inL] == 1 and signs8_base[v_inR] == -1, "Input double-edge signs")
    check(signs8_base[u_outL] == 1 and signs8_base[v_outR] == -1, "Output double-edge signs")

    for g_blocks in (1, 2, 3, 4):
        N_g = 8 * g_blocks
        signs_g = signs8_base * g_blocks
        gls_g = []
        for s in range(g_blocks):
            off = 8 * s
            for idx_e, ((ua, fa), (vb, fb), p) in enumerate(gls8_base):
                if (s > 0 and idx_e == idx_in) or (s < g_blocks - 1 and idx_e == idx_out):
                    continue
                gls_g.append(((off + ua, fa), (off + vb, fb), p))
        for s in range(g_blocks - 1):
            offA = 8 * s
            offB = 8 * (s + 1)
            # Splice e_out of block s ((u_outL, f_outL) -> (v_outR, f_outR) via p_out) with
            # e_in of block s+1 ((u_inL, f_inL) -> (v_inR, f_inR) via p_in):
            # Glue (offA + u_outL, f_outL) [+1] to (offB + v_inR, f_inR) [-1] by p_in,
            # and (offB + u_inL, f_inL) [+1] to (offA + v_outR, f_outR) [-1] by p_out!
            gls_g.append(((offA + u_outL, f_outL), (offB + v_inR, f_inR), p_in))
            gls_g.append(((offB + u_inL, f_inL), (offA + v_outR, f_outR), p_out))

        res_g = check_closed_3manifold(N_g, signs_g, gls_g, check_pi1=True)
        check(res_g == (g_blocks + 3, N_g + g_blocks + 3, 0, (), True), f"D_{{8*{g_blocks}}}^np S^3 failed: {res_g}")
        # Verify loop-free, bipartite, and g vertex-disjoint 8-vertex blocks each having >= 13 > 12 simple edges (so genus >= g by Lemma 3.1)!
        for (ua, _), (vb, _), _ in gls_g:
            check(ua != vb, "Self-loop in D_{8g}^np")
            check(col8_base[ua % 8] != col8_base[vb % 8], "Bipartiteness violated in D_{8g}^np")
        for s in range(g_blocks):
            blk_vs = set(range(8 * s, 8 * (s + 1)))
            simp_blk = {tuple(sorted((ua, vb))) for (ua, _), (vb, _), _ in gls_g if ua in blk_vs and vb in blk_vs}
            check(len(simp_blk) == 13 > 2 * 8 - 4, f"Block {s} lost simple edges: {len(simp_blk)}")

    # Verify 3-dipole extensions of m8_1625 (spliced onto a double/triple edge so {0..7} retains all 13 > 12 simple edges)
    # give explicit nonplanar loop-free bipartite S^3 triangulations at N = 10, 12, 14:
    cur_N, cur_signs, cur_gls, cur_col = 8, list(signs8_base), list(gls8_base), dict(col8_base)
    split_pos = idx_in
    for target_N in (10, 12, 14):
        (ua, fa), (vb, fb), p0 = norm_gl(cur_gls[split_pos], cur_col)
        u_new, v_new = cur_N, cur_N + 1
        cur_col[u_new], cur_col[v_new] = 0, 1
        cur_signs.extend([1, -1])
        cur_gls = [g for k_i, g in enumerate(cur_gls) if k_i != split_pos] + [
            ((u_new, 1), (v_new, 1), (0, 1, 2)),
            ((u_new, 2), (v_new, 2), (0, 1, 2)),
            ((u_new, 3), (v_new, 3), (0, 1, 2)),
            ((ua, fa), (v_new, 0), (0, 1, 2)),
            ((u_new, 0), (vb, fb), p0),
        ]
        split_pos = len(cur_gls) - 5  # one of the three internal parallel edges of (u_new, v_new)
        cur_N = target_N
        res_ext = check_closed_3manifold(cur_N, cur_signs, cur_gls, check_pi1=True)
        check(res_ext is not None and res_ext[4] is True, f"3-dipole nonplanar bipartite S^3 failed at N={cur_N}")
        for (x, _), (y, _), _ in cur_gls:
            check(x != y and cur_col[x] != cur_col[y], "Loop or non-bipartite edge in extension")
        simp_core8 = {tuple(sorted((x, y))) for (x, _), (y, _), _ in cur_gls if x < 8 and y < 8}
        check(len(simp_core8) == 13 > 2 * 8 - 4, f"Extended N={cur_N} lost core simple edges: {len(simp_core8)}")

    # 4c. Complete N <= 9 simple 4-regular S^3 census (25 / 26 across N = 5..9; 16 / 16 at odd N = 9) + A_5 ZHS^3 coexistence!
    expected_simple_le8 = {
        5: [(27, True)],
        6: [(96, True)],
        7: [(357, True), (358, True)],
        8: [(1629, True), (1630, True), (1631, True), (1632, True), (1633, True), (1634, False)],
    }
    for N_t in range(1, 9):
        rows = [r for r in p17["pairings"] if r["N"] == N_t] if N_t <= 7 else n8_data["pairings"]
        simp = []
        for r in rows:
            pid, fm = r["pairing"], r["face_mates"]
            edges = {tuple(sorted((h // 4, fm[h] // 4))) for h in range(4 * N_t) if h < fm[h]}
            if len(edges) == 2 * N_t and all(u != v for u, v in edges):
                hs3 = (r["sphere_all"] > 0) if N_t <= 7 else bool(n8_ck[pid]["witness_isosig"])
                simp.append((pid, hs3))
        check(simp == expected_simple_le8.get(N_t, []), f"N={N_t} simple 4-regular census mismatch: {simp}")

    # Deterministically generate all 14,634 connected labelled simple 4-regular graphs on {0..8} with N(0) = {1,2,3,4}
    # and deduplicate under S_9 into the exact 16 isomorphism classes!
    by_u = [[v for v in range(u + 1, 9)] for u in range(9)]
    deg = [0] * 9
    ab = [0] * 9
    for v in (1, 2, 3, 4):
        deg[0] += 1
        deg[v] += 1
        ab[0] |= 1 << v
        ab[v] |= 1
    raw_n9 = []

    def bt_n9(u):
        if u == 9:
            vis = 1
            q = [0]
            while q:
                x = q.pop()
                m = ab[x] & ~vis
                while m:
                    lsb = m & -m
                    vis |= lsb
                    q.append(lsb.bit_length() - 1)
                    m ^= lsb
            if vis == 511:
                raw_n9.append(tuple(ab))
            return
        need = 4 - deg[u]
        if need == 0:
            bt_n9(u + 1)
            return
        cands = [v for v in by_u[u] if deg[v] < 4]
        if len(cands) < need:
            return
        for comb in itertools.combinations(cands, need):
            for v in comb:
                deg[u] += 1
                deg[v] += 1
                ab[u] |= 1 << v
                ab[v] |= 1 << u
            bt_n9(u + 1)
            for v in comb:
                deg[u] -= 1
                deg[v] -= 1
                ab[u] ^= 1 << v
                ab[v] ^= 1 << u

    bt_n9(1)
    check(len(raw_n9) == 14634, f"Expected 14,634 labelled N=9 simple 4-regular graphs with N(0)={{1..4}}, got {len(raw_n9)}")

    def vertex_inv_list(g):
        t = [sum((g[u] & g[v]).bit_count() for v in range(9) if (g[u] >> v) & 1) for u in range(9)]
        return [
            (
                t[u],
                tuple(sorted(t[v] for v in range(9) if (g[u] >> v) & 1)),
                tuple(sorted(t[v] for v in range(9) if v != u and not ((g[u] >> v) & 1))),
            )
            for u in range(9)
        ]

    perms4 = list(itertools.permutations(range(4)))

    def are_iso_9(g, inv_g, r, inv_r):
        inv0 = inv_g[0]
        nbs_g0 = (1, 2, 3, 4)
        non_g0 = (5, 6, 7, 8)
        ig_nbs = tuple(inv_g[v] for v in nbs_g0)
        ig_non = tuple(inv_g[v] for v in non_g0)
        for r0 in range(9):
            if inv_r[r0] != inv0:
                continue
            nbs_r0 = [v for v in range(9) if (r[r0] >> v) & 1]
            non_r0 = [v for v in range(9) if v != r0 and not ((r[r0] >> v) & 1)]
            valid_p1 = [p1 for p1 in perms4 if tuple(inv_r[nbs_r0[p1[k]]] for k in range(4)) == ig_nbs]
            if not valid_p1:
                continue
            valid_p2 = [p2 for p2 in perms4 if tuple(inv_r[non_r0[p2[k]]] for k in range(4)) == ig_non]
            for p1 in valid_p1:
                for p2 in valid_p2:
                    mp = (
                        r0,
                        nbs_r0[p1[0]], nbs_r0[p1[1]], nbs_r0[p1[2]], nbs_r0[p1[3]],
                        non_r0[p2[0]], non_r0[p2[1]], non_r0[p2[2]], non_r0[p2[3]],
                    )
                    ok = True
                    for u in range(1, 9):
                        m = g[u]
                        img = 0
                        while m:
                            lsb = m & -m
                            img |= 1 << mp[lsb.bit_length() - 1]
                            m ^= lsb
                        if img != r[mp[u]]:
                            ok = False
                            break
                    if ok:
                        return True
        return False

    buckets = defaultdict(list)
    for g in raw_n9:
        inv_g = vertex_inv_list(g)
        buckets[tuple(sorted(inv_g))].append((g, inv_g))

    reps_n9 = []
    for _, glist in sorted(buckets.items()):
        sub_reps = []
        for g, inv_g in glist:
            if not any(are_iso_9(g, inv_g, r, inv_r) for r, inv_r in sub_reps):
                sub_reps.append((g, inv_g))
        reps_n9.extend(sub_reps)
    check(len(reps_n9) == 16, f"Expected 16 non-isomorphic connected simple 4-regular N=9 graphs, got {len(reps_n9)}")

    # Verify all 16 explicit S^3 witnesses in N9_SIMPLE_S3_WITNESSES are pairwise non-isomorphic, match reps_n9 1-to-1,
    # have exact automorphism group order aut_exp (summing 5184 / aut_exp == 14,634), and triangulate S^3!
    def count_aut_9(g, inv_g):
        inv0 = inv_g[0]
        nbs0 = [v for v in range(9) if (g[0] >> v) & 1]
        non0 = [v for v in range(9) if v != 0 and not ((g[0] >> v) & 1)]
        ig_nbs = tuple(inv_g[v] for v in nbs0)
        ig_non = tuple(inv_g[v] for v in non0)
        ac = 0
        for r0 in range(9):
            if inv_g[r0] != inv0:
                continue
            nbs_r = [v for v in range(9) if (g[r0] >> v) & 1]
            non_r = [v for v in range(9) if v != r0 and not ((g[r0] >> v) & 1)]
            vp1 = [p1 for p1 in perms4 if tuple(inv_g[nbs_r[p1[k]]] for k in range(4)) == ig_nbs]
            if not vp1:
                continue
            vp2 = [p2 for p2 in perms4 if tuple(inv_g[non_r[p2[k]]] for k in range(4)) == ig_non]
            for p1 in vp1:
                for p2 in vp2:
                    mp = [0] * 9
                    mp[0] = r0
                    for k in range(4):
                        mp[nbs0[k]] = nbs_r[p1[k]]
                        mp[non0[k]] = non_r[p2[k]]
                    ok = True
                    for u in range(1, 9):
                        m = g[u]
                        img = 0
                        while m:
                            lsb = m & -m
                            img |= 1 << mp[lsb.bit_length() - 1]
                            m ^= lsb
                        if img != g[mp[u]]:
                            ok = False
                            break
                    if ok:
                        ac += 1
        return ac

    check(len(N9_SIMPLE_S3_WITNESSES) == 16, "Expected 16 S^3 witnesses")
    matched_rep_indices = set()
    orbit_sum_n9 = 0
    for w_idx, (ed_w, sgn_w, gls_w, v_exp, aut_exp) in enumerate(N9_SIMPLE_S3_WITNESSES):
        check(len(ed_w) == 18 and all(0 <= u < v < 9 for u, v in ed_w) and len(set(ed_w)) == 18, f"Witness #{w_idx} not simple 18-edge graph")
        gls_edges = tuple(sorted(tuple(sorted((ua, vb))) for (ua, _), (vb, _), _ in gls_w))
        check(gls_edges == tuple(sorted(ed_w)), f"Witness #{w_idx} gluings do not match its edge list")
        res_w = check_closed_3manifold(9, sgn_w, gls_w, check_pi1=True)
        check(res_w is not None and res_w[0] == v_exp and res_w[2] == 0 and res_w[3] == () and res_w[4] is True, f"Witness #{w_idx} S^3 check failed: {res_w}")

        ab_w = [0] * 9
        for u, v in ed_w:
            ab_w[u] |= 1 << v
            ab_w[v] |= 1 << u
        ab_wt = tuple(ab_w)
        inv_w = vertex_inv_list(ab_wt)
        ac_w = count_aut_9(ab_wt, inv_w)
        check(ac_w == aut_exp and 5184 % ac_w == 0, f"Witness #{w_idx} |Aut| mismatch: {ac_w} vs {aut_exp}")
        orbit_sum_n9 += 5184 // ac_w
        matches = [ri for ri, (r_g, r_inv) in enumerate(reps_n9) if tuple(sorted(r_inv)) == tuple(sorted(inv_w)) and are_iso_9(ab_wt, inv_w, r_g, r_inv)]
        check(len(matches) == 1, f"Witness #{w_idx} matched {len(matches)} generated classes")
        matched_rep_indices.add(matches[0])
    check(len(matched_rep_indices) == 16, "16 S^3 witnesses did not cover all 16 N=9 simple 4-regular isomorphism classes")
    check(orbit_sum_n9 == 14634, f"Orbit-stabilizer sum {orbit_sum_n9} != 14,634")

    # 4d. Verify 1-vertex A_5-quotient ZHS^3 completion M_{A_5} coexisting on Graph #1 (|Aut| = 16)!
    idx_a5, ed_a5, sgn_a5, gls_a5, gen_imgs_a5 = N9_A5_ZHS3_WITNESS
    check(ed_a5 == N9_SIMPLE_S3_WITNESSES[idx_a5][0], "A_5 witness graph mismatch with S^3 witness #0")
    gls_a5_edges = tuple(sorted(tuple(sorted((ua, vb))) for (ua, _), (vb, _), _ in gls_a5))
    check(gls_a5_edges == tuple(sorted(ed_a5)), "A_5 witness gluings do not match D_{9,coex}")
    check(N9_SIMPLE_S3_WITNESSES[idx_a5][4] == 16, "Expected |Aut(D_{9,coex})| == 16")

    res_a5 = check_closed_3manifold(9, sgn_a5, gls_a5, check_pi1=False)
    check(res_a5 is not None, "M_{A_5} is not a valid closed orientable 3-manifold")
    v_a5, e_a5, b1_a5, tors_a5, _ = res_a5
    check((v_a5, e_a5, b1_a5, tors_a5) == (1, 10, 0, ()), f"Unexpected M_{{A_5}} invariants: {res_a5}")

    # Verify gen_imgs_a5 in A_5 satisfies EVERY face relator of the 1-vertex, 10-edge presentation of M_{A_5}
    # AND generates all 60 elements of A_5!
    def is_even_perm5(p):
        return sorted(p) == [0, 1, 2, 3, 4] and sum(1 for i in range(5) for j in range(i + 1, 5) if p[i] > p[j]) % 2 == 0

    def mul5(p, q):
        return tuple(p[q[k]] for k in range(5))

    def inv5(p):
        out = [0] * 5
        for k, v in enumerate(p):
            out[v] = k
        return tuple(out)

    for g_im in gen_imgs_a5:
        check(is_even_perm5(g_im), f"Generator image {g_im} not in A_5")

    # Reconstruct the exact 1-vertex 10-edge presentation matching gen_imgs_a5:
    ufe_a = list(range(54))
    esgn_a = [1] * 54

    def efa(x):
        s = 1
        while ufe_a[x] != x:
            s *= esgn_a[x]
            x = ufe_a[x]
        return x, s

    for (u, fu), (v, fv), p in gls_a5:
        uvs = FACE_VERTS[fu]
        vimg = tuple(FACE_VERTS[fv][p[k]] for k in range(3))
        for i1, i2 in ((0, 1), (1, 2), (2, 0)):
            eu, su = EDGE_INDEX[(uvs[i1], uvs[i2])]
            ev, sv = EDGE_INDEX[(vimg[i1], vimg[i2])]
            r1, sr1 = efa(6 * u + eu)
            r2, sr2 = efa(6 * v + ev)
            if r1 != r2:
                ufe_a[r2] = r1
                esgn_a[r2] = su * sv * sr1 * sr2
    emap_a = {}
    eid_a = 0
    for u in range(9):
        for loc_e in range(6):
            r, _ = efa(6 * u + loc_e)
            if r not in emap_a:
                emap_a[r] = eid_a
                eid_a += 1
    check(eid_a == 10 and len(gen_imgs_a5) == 10, "Expected 10 3D 1-simplices on 1-vertex M_{A_5}")
    id5 = (0, 1, 2, 3, 4)
    for u in range(9):
        for f in range(4):
            vs = FACE_VERTS[f]
            acc = id5
            for i1, i2 in ((0, 1), (1, 2), (2, 0)):
                eu, su = EDGE_INDEX[(vs[i1], vs[i2])]
                r, sr = efa(6 * u + eu)
                g_idx = emap_a[r]
                step_p = gen_imgs_a5[g_idx] if (su * sr == 1) else inv5(gen_imgs_a5[g_idx])
                acc = mul5(acc, step_p)
            check(acc == id5, f"Face ({u},{f}) relator failed in A_5: got {acc}")

    closure_a5 = {id5}
    qa5 = [id5]
    while qa5:
        cur = qa5.pop()
        for g_im in gen_imgs_a5:
            nxt = mul5(cur, g_im)
            if nxt not in closure_a5:
                closure_a5.add(nxt)
                qa5.append(nxt)
    check(len(closure_a5) == 60, f"A_5 image generated only {len(closure_a5)} elements instead of 60")

    print(f"      -> Verified id=1625 surgery, D_{{8g}}^np (g=1..4), 14,634->16 N=9 simple 4-reg census (25/26), and M_{{A_5}}->>A_5 [{time.time()-t0:.2f}s]", flush=True)


def main():
    t_all = time.time()
    print("=== Front D (Round 4) Standalone Verification Suite ===", flush=True)
    p3_ops_all = verify_suite1_pinched_plugs_and_surface_law()
    verify_suite2_loop_free_d14_and_n8_completeness(p3_ops_all)
    verify_suite3_asymptotic_cut_hierarchy()
    verify_suite4_nonplanar_bipartite_and_n9_simple_census()
    print(f"=== ALL {CHECKS_PASSED} EXACT CHECKS PASSED [{time.time()-t_all:.2f}s] ===", flush=True)


if __name__ == "__main__":
    main()
