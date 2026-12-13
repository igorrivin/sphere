#!/usr/bin/env python3
"""Standalone exact rational and unnamed round-trip verifier for Front B Round 5:
  worklogs/two-hop-core-integrals-and-spliced-polygon-ribbon-bounds.md

Pure Python 3 standard library only (zero external dependencies, zero sibling-script imports).
Uses an explicit `check(...)` counter raising RuntimeError on failure and contains ZERO `assert`
statements (verified at startup via `ast.parse`), so execution and check counts are identical
under `python3 -B` and `python3 -B -O`.

Suites verified:
  0. Self-inspection (`0` AST Assert nodes), exact integer-scaled 18-digit decimal truncations
     cross-checked directly against the markdown note, strict exponent hierarchy, bit-budget
     prefactors, and exact floor inequalities across a full period n = 1..21492.
  1. Lemma 1(1) exact all-degree vertex-link decomposition (ruling out >1 weight-2 singleton,
     weight-2-in-triple, and all connected 3-triple link components), polynomial inequalities,
     symbolic link-component integrals I_d and J_d for d = 2..35, and Theorem 1 pointwise
     convex-combination bounds c_d <= 2468/5373 across all degrees d >= 2 plus ledger slacks.
  2. Exhaustive canonical subset-mask two-hop closure verification of every subcase in
     Lemma 1(2)-(4): (L1) non-hinge d=2 (2,549 base + Pasch P_6 rank-deficit extensions -> 617/1260),
     (L2)/(H2) (2,3)-bowtie pair (1,702 extensions -> 4303/9240 and 121/280), (L3) d=2 with d(w)>=4
     (-> 1187/2520), (H1) non-hinge d=3 (-> 61/140), (H3) d=3 with d(w)>=3 (27,954 base + twin-bowtie
     T_7 rank-deficit extensions -> 1123/2520), and Part (4) double-bowtie d=4 (-> 547/1260).
  3. Proposition 1 exact minimum reduced-core thresholds: non-existence for 1 <= m <= 6,
     exhaustive m = 7 classification proving uniqueness of Fano PG(2, 2) over Q (m_min(Q) = 7,
     |det| = 24, r_min = 3 = floor(2468*7/5373)) and non-existence over F_2, m = 8 3-regular linear
     core H_8 (m_min(F_2) = 8, det = -27 = 1 mod 2, r_min = 3 = floor(2468*8/5373)), and unnamed
     round-trip decoding on relabelled two-sided (U, T) dart tables for F_7^k and H_8^k.
  4. End-to-end unnamed encoders and decoders across Theorem 1(2), Theorem 2(1)-(3), and
     Theorem 3(1)-(3) over both F_2 and Q, non-vacuously exercising H_2, dynamic H_4, H_6, H_8(a),
     H_8(b), provisional-minor 1-for-4 exceptional wing-pair signed-cycle paths (R_wb), degree-1
     peeling, and BOTH core branches (2-hop random-order seeds and actual-dart spliced-polygon
     `decode_gap` traces R_poly) across relabelled synthetic cores and native plane maps.
"""

from __future__ import annotations

import ast
from collections import Counter, defaultdict, deque
from fractions import Fraction
import functools
import itertools
from math import comb, isqrt
from pathlib import Path
import random


CHECKS_PASSED = 0


def check(condition: bool, message: str = "Verification check failed") -> None:
    global CHECKS_PASSED
    if not condition:
        raise RuntimeError(message)
    CHECKS_PASSED += 1


# ---------------------------------------------------------------------------
# Basic arithmetic, permutation, matrix, and hypergraph helpers
# ---------------------------------------------------------------------------


def dec_trunc(frac: Fraction, digits: int = 18) -> str:
    check(frac >= 0, "Expected non-negative Fraction in dec_trunc")
    ip = frac.numerator // frac.denominator
    rem = frac.numerator % frac.denominator
    scaled = (rem * (10 ** digits)) // frac.denominator
    return f"{ip}.{scaled:0{digits}d}"


def cyc_count(perm: list[int]) -> int:
    m = len(perm)
    vis = [False] * m
    cnt = 0
    for i in range(m):
        if not vis[i]:
            cnt += 1
            cur = i
            while not vis[cur]:
                vis[cur] = True
                cur = perm[cur]
    return cnt


def compute_faces(A: list[int], U: list[int]) -> tuple[list[int], list[list[int]], list[int]]:
    n_darts = len(A)
    ai = [0] * n_darts
    for i, x in enumerate(A):
        ai[x] = i
    F = [ai[U[x]] for x in range(n_darts)]
    vis = [False] * n_darts
    faces: list[list[int]] = []
    face_of = [0] * n_darts
    for d in range(n_darts):
        if not vis[d]:
            cyc = []
            cur = d
            while not vis[cur]:
                vis[cur] = True
                cyc.append(cur)
                face_of[cur] = len(faces)
                cur = F[cur]
            faces.append(cyc)
    return F, faces, face_of


def ut_components(U: list[int], T: list[int]) -> list[list[int]]:
    n_darts = len(U)
    vis = [False] * n_darts
    comps: list[list[int]] = []
    for d in range(n_darts):
        if not vis[d]:
            comp = []
            st = [d]
            vis[d] = True
            while st:
                u = st.pop()
                comp.append(u)
                for w in (U[u], T[u]):
                    if not vis[w]:
                        vis[w] = True
                        st.append(w)
            comps.append(comp)
    return comps


def int_det(mat: list[list[int]]) -> int:
    m = len(mat)
    if m == 0:
        return 1
    if m == 1:
        return mat[0][0]
    if m == 2:
        return mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0]
    grid = [[Fraction(x) for x in row] for row in mat]
    det = Fraction(1)
    for col in range(m):
        piv = next((r for r in range(col, m) if grid[r][col] != 0), None)
        if piv is None:
            return 0
        if piv != col:
            grid[col], grid[piv] = grid[piv], grid[col]
            det = -det
        pv = grid[col][col]
        det *= pv
        for r in range(col + 1, m):
            if grid[r][col] != 0:
                fac = grid[r][col] / pv
                for c in range(col, m):
                    grid[r][c] -= fac * grid[col][c]
    check(det.denominator == 1, "Non-integer determinant for integer matrix")
    return int(det)


def rank_f2_cols(row_ids: list[int], cols: list[dict[int, int]]) -> list[int]:
    r_pos = {r: i for i, r in enumerate(row_ids)}
    pivots: dict[int, int] = {}
    chosen: list[int] = []
    for idx, col in enumerate(cols):
        mask = 0
        for r, val in col.items():
            if r in r_pos and (val % 2 != 0):
                mask |= 1 << r_pos[r]
        cur = mask
        while cur:
            lsb = (cur & -cur).bit_length() - 1
            if lsb in pivots:
                cur ^= pivots[lsb]
            else:
                pivots[lsb] = cur
                chosen.append(idx)
                break
        if len(chosen) == len(row_ids):
            break
    return chosen


def rank_q_cols(row_ids: list[int], cols: list[dict[int, int]]) -> list[int]:
    m = len(row_ids)
    pivots: dict[int, list[Fraction]] = {}
    chosen: list[int] = []
    for idx, col in enumerate(cols):
        vec = [Fraction(col.get(r, 0)) for r in row_ids]
        if not any(vec):
            continue
        w = list(vec)
        for p_idx in sorted(pivots.keys()):
            if w[p_idx] != 0:
                fac = w[p_idx]
                pv = pivots[p_idx]
                for j in range(p_idx, m):
                    w[j] -= fac * pv[j]
        nz = next((j for j in range(m) if w[j] != 0), None)
        if nz is not None:
            inv = Fraction(1, 1) / w[nz]
            pivots[nz] = [x * inv for x in w]
            chosen.append(idx)
            if len(chosen) == m:
                break
    return chosen


def cl_hyper(edges: list[tuple[int, ...]] | tuple[tuple[int, ...], ...] | list[frozenset[int]], seed_set: set[int]) -> set[int]:
    known = set(seed_set)
    changed = True
    while changed:
        changed = False
        for e in edges:
            rem = [v for v in e if v not in known]
            if len(rem) == 1:
                known.add(rem[0])
                changed = True
    return known


def valid_core_sub(n_verts: int, edges: list[tuple[int, ...]] | tuple[tuple[int, ...], ...]) -> bool:
    """Check reduced-core sub-hypergraph conditions (C1 subset, C2: G1/G2/H8(a), C3: no wing-pair edge)."""
    check(all(0 <= v < n_verts for e in edges for v in e), "Edge vertex out of range in valid_core_sub")
    fsets = [frozenset(e) for e in edges]
    if len(set(fsets)) != len(fsets):
        return False
    if any(len(s) not in (2, 3) for s in fsets):
        return False
    for z in range(n_verts):
        if len(cl_hyper(fsets, {z})) > 2:
            return False
    for z1 in range(n_verts):
        for z2 in range(z1 + 1, n_verts):
            if len(cl_hyper(fsets, {z1, z2})) > 4:
                return False
    w3 = [s for s in fsets if len(s) == 3]
    for i in range(len(w3)):
        for j in range(i + 1, len(w3)):
            for k in range(j + 1, len(w3)):
                if len(w3[i] | w3[j] | w3[k]) <= 4:
                    return False
    fset_all = set(fsets)
    for i in range(len(w3)):
        for j in range(i + 1, len(w3)):
            inter = w3[i] & w3[j]
            if len(inter) == 2:
                wings = (w3[i] | w3[j]) - inter
                if wings in fset_all:
                    return False
    return True


_P1_CACHE: dict[tuple[int, tuple[int, ...]], Fraction] = {}


def exact_p1_subset(n_verts: int, u: int, edges: list[tuple[int, ...]] | tuple[tuple[int, ...], ...]) -> Fraction:
    """Exact rational probability p_1(u) = P(u in S(X)) via O(1)-amortized subset-closure DP."""
    check(0 <= u < n_verts and all(0 <= v < n_verts for e in edges for v in e), "Vertex out of range in exact_p1_subset")
    m = n_verts - 1
    order = [u] + [v for v in range(n_verts) if v != u]
    rm = {v: i for i, v in enumerate(order)}
    edge_masks_list: list[int] = []
    for e in edges:
        mask = 0
        for v in e:
            mask |= 1 << rm[v]
        edge_masks_list.append(mask)
    key = (m, tuple(sorted(edge_masks_list)))
    cached = _P1_CACHE.get(key)
    if cached is not None:
        return cached

    edge_masks = list(key[1])
    closures = [0] * (1 << m)
    # Propagate empty seed set (0):
    counts_fail_by_k = [0] * (m + 1)
    counts_fail_by_k[0] = 1
    for sub in range(1, 1 << m):
        lsb = sub & -sub
        prev = sub ^ lsb
        shifted_bit = lsb << 1
        prev_cl = closures[prev]
        if prev_cl & shifted_bit:
            cl_cur = prev_cl
        else:
            cl_cur = prev_cl | shifted_bit
            if not (cl_cur & 1):
                while True:
                    added = 0
                    for em in edge_masks:
                        unk = em & ~cl_cur
                        if unk and (unk & (unk - 1)) == 0:
                            added |= unk
                    if not added:
                        break
                    cl_cur |= added
                    if cl_cur & 1:
                        break
        closures[sub] = cl_cur
        if not (cl_cur & 1):
            counts_fail_by_k[sub.bit_count()] += 1

    ans = sum((Fraction(counts_fail_by_k[k], (m + 1) * comb(m, k)) for k in range(m + 1)), Fraction(0))
    _P1_CACHE[key] = ans
    return ans


# ---------------------------------------------------------------------------
# Suite 0: Zero-assert AST check, exact decimal checks, bit budgets, & floors
# ---------------------------------------------------------------------------


def run_suite_0_ast_decimals_and_floors() -> None:
    this_path = Path(__file__).resolve()
    source = this_path.read_text(encoding="utf-8")
    tree = ast.parse(source, filename=str(this_path))
    assert_nodes = [node for node in ast.walk(tree) if isinstance(node, ast.Assert)]
    check(len(assert_nodes) == 0, f"Found forbidden assert statement(s): {len(assert_nodes)}")

    md_path = this_path.parent / "two-hop-core-integrals-and-spliced-polygon-ribbon-bounds.md"
    check(md_path.is_file(), f"Missing research note {md_path}")
    md_text = md_path.read_text(encoding="utf-8")

    E_star = Fraction(2468, 5373)
    E_sasha = Fraction(4216, 8799)
    E_poly_base = Fraction(400, 831)
    E_deg2_cyc = Fraction(56, 113)
    E_pr10 = Fraction(64, 129)
    check(E_star < E_sasha < E_poly_base < E_deg2_cyc < E_pr10 < Fraction(1, 2))
    check(E_sasha - E_star == Fraction(312212, 15759009))

    rib4_star = (3 + E_star) / 4
    rib4_sasha = (3 + E_sasha) / 4
    rib4_pr10 = Fraction(451, 516)
    check(rib4_star == Fraction(18587, 21492))
    check(rib4_star < rib4_sasha < rib4_pr10 < Fraction(7, 8))

    rib5_star = (4 + E_star) / 5
    rib5_sasha = (4 + E_sasha) / 5
    rib5_pr10 = Fraction(116, 129)
    check(rib5_star == Fraction(4792, 5373))
    check(rib5_star < rib5_sasha < rib5_pr10 < Fraction(9, 10))

    cw_forest = 1 - Fraction(2905, 5373 * 3)
    check(cw_forest == Fraction(13214, 16119))
    check(cw_forest < Fraction(322, 387) < rib4_star < Fraction(7, 8))

    beta_H_thresh = Fraction(7121, 10746)
    check(beta_H_thresh > Fraction(133, 258))
    check(1 - Fraction(2905, 5373) / (3 + 2 * beta_H_thresh) == Fraction(7, 8))

    # Quadratic crossover 10746 * beta^2 + 10309 * beta - 5810 = 0:
    disc = 10309 * 10309 + 4 * 10746 * 5810
    check(disc == 356012521)
    check(4 * 2468 - 10309 == -437)
    beta_18 = f"0.{(isqrt(disc * (10 ** 36)) - 10309 * (10 ** 18)) // 21492:018d}"
    ecross_18 = f"0.{(isqrt(disc * (10 ** 36)) - 437 * (10 ** 18)) // 21492:018d}"

    expected_decimals = [
        dec_trunc(E_star, 18),
        dec_trunc(E_sasha, 18),
        dec_trunc(E_sasha - E_star, 18),
        dec_trunc(rib4_star, 18),
        dec_trunc(rib4_sasha, 18),
        dec_trunc(rib5_star, 18),
        dec_trunc(rib5_sasha, 18),
        dec_trunc(cw_forest, 18),
        dec_trunc(beta_H_thresh, 18),
        dec_trunc(Fraction(133, 258), 18),
        dec_trunc(Fraction(617, 1260), 18),
        dec_trunc(Fraction(1123, 2520), 18),
        dec_trunc(Fraction(547, 1260), 18),
        beta_18,
        ecross_18,
    ]
    for d_str in expected_decimals:
        check(d_str in md_text, f"Exact 18-digit decimal {d_str} missing or mismatched in markdown note")

    # Section 4 explicit bit-budget prefactor arithmetic:
    # R_poly = (48, 1), R_wb_gen = (28, 16), R_wb_bun = (16, 16)
    check((46 + 48, 16 + 1) == (94, 17))
    check((51 + 28 + 48, 21 + 16 + 1) == (127, 38))
    check((58 + 48, 16 + 1) == (106, 17))
    check((63 + 28 + 48, 21 + 16 + 1) == (139, 38))
    check((75 + 28 + 48, 20 + 16 + 1) == (151, 37))
    check((76 + 16 + 48, 21 + 16 + 1) == (140, 38))
    check((65 + 48, 15 + 1) == (113, 16))
    check((70 + 16 + 48, 20 + 16 + 1) == (134, 37))
    check((100 + 28 + 48, 33 + 16 + 1) == (176, 50))

    # Exact floor inequalities across a full modular period n = 1..21492 (21492 = 4 * 5373):
    for n in range(1, 21493):
        # Theorem 2(2) multi-face floor at extremes and midpoint:
        for c1 in {0, 1, n // 2, n}:
            if c1 <= n:
                lhs = c1 + (2468 * (n + 1 - c1)) // 5373
                rhs = (2468 * (n + 1) + 2905 * c1) // 5373
                check(lhs == rhs)
        # Welded octahedron n = 3k - 1 => (n + 1)/3 <= S_0(n):
        if (n + 1) % 3 == 0:
            check((n + 1) // 3 <= (2468 * (n + 1)) // 5373)
        # Theorem 3(1) Four-Colour floor:
        k4_min = (n + 2 + 3) // 4
        for k in {k4_min, min(k4_min + 1, n + 1), (n + 1 + k4_min) // 2, n + 1}:
            check(n + 1 - k + (2468 * k) // 5373 <= (18587 * n + 15682) // 21492)
        # Theorem 3(2) Five-Colour floor:
        k5_min = (n + 2 + 4) // 5
        for k in {k5_min, min(k5_min + 1, n + 1), (n + 1 + k5_min) // 2, n + 1}:
            check(n + 1 - k + (2468 * k) // 5373 <= (4792 * n + 4211) // 5373)


# ---------------------------------------------------------------------------
# Suite 1: Lemma 1(1) link decomposition, polynomial integrals, & Theorem 1
# ---------------------------------------------------------------------------


def poly_mul(p: list[int], q: list[int]) -> list[int]:
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def poly_int_01(p: list[int]) -> Fraction:
    return sum((Fraction(c, i + 1) for i, c in enumerate(p)), Fraction(0))


def run_suite_1_link_decomposition_and_integrals() -> None:
    # 1. Exhaustive link exclusion checks at vertex u = 0:
    check(not valid_core_sub(3, [(0, 1), (0, 2)]), "Two weight-2 singletons must violate G1")
    check(not valid_core_sub(3, [(0, 1), (0, 1, 2)]), "Weight-2 singleton meeting triple must violate G1")
    link_pairs = list(itertools.combinations(range(1, 7), 2))
    for comb3 in itertools.combinations(link_pairs, 3):
        adj: dict[int, set[int]] = {}
        for a, b in comb3:
            adj.setdefault(a, set()).add(b)
            adj.setdefault(b, set()).add(a)
        st = [comb3[0][0]]
        vis = {st[0]}
        while st:
            cur = st.pop()
            for nb in adj[cur]:
                if nb not in vis:
                    vis.add(nb)
                    st.append(nb)
        if len(vis) == len(adj):
            triples = [(0, a, b) for a, b in comb3]
            vs = sorted({v for e in triples for v in e})
            rm = {v: i for i, v in enumerate(vs)}
            check(
                not valid_core_sub(len(vs), [tuple(rm[v] for v in e) for e in triples]),
                "Connected 3-triple link component unexpectedly survived (C2)",
            )

    # 2. Exact polynomial identities and link-component integrals I_d, J_d:
    g1 = [1, -1]          # 1 - x
    g2 = [1, 0, -1]       # 1 - x^2
    g3 = [1, 0, -2, 1]    # 1 - 2x^2 + x^3
    g2_sq = poly_mul(g2, g2)
    # g_2(x) - g_1(x) = x - x^2 = x(1 - x) >= 0 on [0, 1]
    check([g2[i] - (g1[i] if i < len(g1) else 0) for i in range(3)] == [0, 1, -1])
    # g_3(x) - g_2(x)^2 = x^3 - x^4 = x^3(1 - x) >= 0 on [0, 1]
    check([(g3[i] if i < len(g3) else 0) - g2_sq[i] for i in range(5)] == [0, 0, 0, 1, -1])

    check(poly_int_01(poly_mul(g1, g2)) == Fraction(5, 12))
    check(poly_int_01(poly_mul(g1, g2_sq)) == Fraction(11, 30))
    check(poly_int_01(poly_mul(g1, g3)) == Fraction(23, 60))
    check(poly_int_01(poly_mul(poly_mul(g1, g2), g3)) == Fraction(12, 35))
    check(poly_int_01(poly_mul(g2_sq, g2_sq)) == Fraction(128, 315))
    check(poly_int_01(poly_mul(g2_sq, g3)) == Fraction(71, 168) and Fraction(71, 168) < Fraction(547, 1260))

    I_vals: dict[int, Fraction] = {}
    J_vals: dict[int, Fraction] = {}
    for d in range(2, 36):
        p = [1]
        if d % 2 == 1:
            p = poly_mul(p, g2)
        for _ in range(d // 2):
            p = poly_mul(p, g3)
        I_vals[d] = poly_int_01(p)

        q = list(g1)
        if (d - 1) % 2 == 1:
            q = poly_mul(q, g2)
        for _ in range((d - 1) // 2):
            q = poly_mul(q, g3)
        J_vals[d] = poly_int_01(q)
        check(0 < J_vals[d] < I_vals[d] < 1)

    check(I_vals[2] == Fraction(7, 12))
    check(I_vals[3] == Fraction(29, 60))
    check(I_vals[4] == Fraction(31, 70))
    check(I_vals[5] == Fraction(124, 315))
    check(I_vals[6] == Fraction(31, 84))
    for d in range(2, 34):
        check(I_vals[d + 1] < I_vals[d] and I_vals[d + 2] < I_vals[d])

    # Cross-check 1-hop subset-mask p_1 against polynomial integral on pure link hypergraphs:
    check(exact_p1_subset(4, 0, [(0, 1), (0, 2, 3)]) == Fraction(5, 12))
    check(exact_p1_subset(6, 0, [(0, 1), (0, 2, 3), (0, 4, 5)]) == Fraction(11, 30))
    check(exact_p1_subset(5, 0, [(0, 1), (0, 2, 3), (0, 2, 4)]) == Fraction(23, 60))
    check(exact_p1_subset(7, 0, [(0, 1, 2), (0, 1, 3), (0, 4, 5), (0, 4, 6)]) == Fraction(31, 70))
    check(exact_p1_subset(9, 0, [(0, 1, 2), (0, 3, 4), (0, 5, 6), (0, 7, 8)]) == Fraction(128, 315))
    check(exact_p1_subset(8, 0, [(0, 1, 2), (0, 1, 3), (0, 4, 5), (0, 6, 7)]) == Fraction(71, 168))

    # 3. Theorem 1 pointwise convex-combination bounds across all d >= 2:
    x_star = Fraction(560, 597)
    y_star = 1 - x_star
    check(y_star == Fraction(37, 597))
    E_star = Fraction(2468, 5373)

    a2 = Fraction(617, 1260)
    a3 = Fraction(1123, 2520)
    a4 = Fraction(547, 1260)
    a5 = Fraction(124, 315)
    a6_cap = Fraction(31, 84)

    c2 = x_star * a2 + y_star * Fraction(0)
    c3 = x_star * a3 + y_star * Fraction(2, 3)
    c4 = x_star * a4 + y_star * Fraction(3, 4)
    c5 = x_star * a5 + y_star * Fraction(4, 5)
    c_inf_cap = x_star * a6_cap + y_star * Fraction(1)

    check(c2 == E_star)
    check(c3 == E_star)
    check(c4 == Fraction(9751, 21492) and c4 < E_star)
    check(c5 == Fraction(11252, 26865) and c5 < E_star)
    check(c_inf_cap == Fraction(731, 1791) and c_inf_cap == Fraction(2193, 5373) and c_inf_cap < E_star)
    for d in range(6, 500):
        cd_cap = x_star * a6_cap + y_star * Fraction(d - 1, d)
        check(cd_cap < c_inf_cap < E_star)

    # Preprocessing ledger slacks:
    check(4 * 2468 - 5373 == 4499 and 4499 > 0)
    check(3 * 2468 - 5373 == 2031 and 2031 > 0)
    check(5 * 2468 - 2 * 5373 == 1594 and 1594 > 0)


# ---------------------------------------------------------------------------
# Suite 2: Exhaustive two-hop core-extension subcases of Lemma 1(2)-(4)
# ---------------------------------------------------------------------------


def run_suite_2_exhaustive_two_hop_subcases() -> None:
    # --- Subcase (L1): Non-hinge d(u) = 2: E1=(0,1,2), E2=(0,3,4) ---
    base_l1: set[tuple[int, tuple[tuple[int, ...], ...]]] = set()

    def gen_l1(edges_so_far: tuple[tuple[int, ...], ...], next_fresh: int) -> None:
        verts = sorted({v for e in edges_so_far for v in e})
        if not valid_core_sub(len(verts), edges_so_far):
            return
        uncov = [v for v in (1, 2, 3, 4) if sum(1 for e in edges_so_far if v in e) < 2]
        if uncov:
            v_star = uncov[0]
            existing = [x for x in verts if x not in (0, v_star)]
            pool = existing + [next_fresh, next_fresh + 1]
            for sz in (2, 3):
                for r in itertools.combinations(pool, sz - 1):
                    if (next_fresh + 1 in r) and (next_fresh not in r):
                        continue
                    nf = next_fresh + (1 if next_fresh in r else 0) + (1 if (next_fresh + 1) in r else 0)
                    e_new = tuple(sorted((v_star,) + r))
                    if e_new not in edges_so_far:
                        gen_l1(edges_so_far + (e_new,), nf)
            return
        base_l1.add((len(verts), tuple(sorted(edges_so_far))))

    gen_l1(((0, 1, 2), (0, 3, 4)), 5)
    check(len(base_l1) == 2549, f"Expected 2549 base (L1) configs, got {len(base_l1)}")

    pasch_A = ((0, 1, 2), (0, 3, 4), (1, 3, 5), (2, 4, 5))
    pasch_B = ((0, 1, 2), (0, 3, 4), (1, 4, 5), (2, 3, 5))
    max_non_pasch_l1 = Fraction(0)
    pasch_hits = 0
    for nv, redges in base_l1:
        p = exact_p1_subset(nv, 0, redges)
        if redges in (pasch_A, pasch_B):
            check(nv == 6 and p == Fraction(1, 2))
            pasch_hits += 1
        else:
            check(p <= Fraction(17, 35))
            if p > max_non_pasch_l1:
                max_non_pasch_l1 = p
    check(pasch_hits == 2 and max_non_pasch_l1 == Fraction(17, 35))

    # Add 2 mandatory rank-support columns on S_0 \ {0} = {1,2,3,4,5} to Pasch P_6 (by 3<->4 symmetry, pasch_A suffices, check both!):
    max_pasch_ext = Fraction(0)
    for base_p in (pasch_A, pasch_B):
        cand_col1: list[tuple[int, tuple[int, ...]]] = []
        for v_s in range(1, 6):
            for sz in (2, 3):
                for r in itertools.combinations([x for x in range(1, 8) if x != v_s], sz - 1):
                    if (7 in r) and (6 not in r):
                        continue
                    e1 = tuple(sorted((v_s,) + r))
                    if e1 not in base_p:
                        nv1 = max(6, max(e1) + 1)
                        if valid_core_sub(nv1, base_p + (e1,)):
                            cand_col1.append((nv1, e1))
        seen_e1: set[tuple[int, ...]] = set()
        for nv1, e1 in cand_col1:
            if e1 in seen_e1:
                continue
            seen_e1.add(e1)
            edges1 = base_p + (e1,)
            seen_e2: set[tuple[int, ...]] = set()
            for v_s2 in range(1, 6):
                for sz2 in (2, 3):
                    for r2 in itertools.combinations([x for x in range(1, nv1 + 2) if x != v_s2], sz2 - 1):
                        if (nv1 + 1 in r2) and (nv1 not in r2):
                            continue
                        e2 = tuple(sorted((v_s2,) + r2))
                        if e2 not in edges1 and e2 not in seen_e2:
                            seen_e2.add(e2)
                            nv2 = max(nv1, max(e2) + 1)
                            edges2 = edges1 + (e2,)
                            if valid_core_sub(nv2, edges2):
                                p2 = exact_p1_subset(nv2, 0, edges2)
                                if p2 > max_pasch_ext:
                                    max_pasch_ext = p2
    check(max_pasch_ext == Fraction(617, 1260))

    # --- Subcases (L2) and (H2): Bowtie pair (w=1 deg 2, u=0 deg 3): E1=(0,1,2), E2=(0,1,3), E3=(0,4,5) ---
    # First confirm E3 on u=0 cannot be weight-2 or meet {1,2,3} under valid_core_sub:
    for sz3 in (2, 3):
        for r3 in itertools.combinations([1, 2, 3, 4, 5], sz3 - 1):
            e3_cand = tuple(sorted((0,) + r3))
            if e3_cand not in ((0, 1, 2), (0, 1, 3)):
                vs_c = sorted({v for e in ((0, 1, 2), (0, 1, 3), e3_cand) for v in e})
                rm_c = {v: i for i, v in enumerate(vs_c)}
                if valid_core_sub(len(vs_c), [tuple(rm_c[v] for v in e) for e in ((0, 1, 2), (0, 1, 3), e3_cand)]):
                    check(sz3 == 3 and not (set(r3) & {1, 2, 3}))

    base_3b: set[tuple[int, tuple[tuple[int, ...], ...]]] = set()

    def gen_3b(edges_so_far: tuple[tuple[int, ...], ...], next_fresh: int) -> None:
        verts = sorted({v for e in edges_so_far for v in e})
        if not valid_core_sub(len(verts), edges_so_far):
            return
        uncov = [v for v in (2, 3, 4, 5) if sum(1 for e in edges_so_far if v in e) < 2]
        if uncov:
            v_star = uncov[0]
            existing = [x for x in verts if x not in (0, 1, v_star)]
            pool = existing + [next_fresh, next_fresh + 1]
            for sz in (2, 3):
                for r in itertools.combinations(pool, sz - 1):
                    if (next_fresh + 1 in r) and (next_fresh not in r):
                        continue
                    nf = next_fresh + (1 if next_fresh in r else 0) + (1 if (next_fresh + 1) in r else 0)
                    e_new = tuple(sorted((v_star,) + r))
                    if e_new not in edges_so_far:
                        gen_3b(edges_so_far + (e_new,), nf)
            return
        base_3b.add((len(verts), tuple(sorted(edges_so_far))))

    gen_3b(((0, 1, 2), (0, 1, 3), (0, 4, 5)), 6)
    check(len(base_3b) == 1702, f"Expected 1702 unique sorted Case (L2)/(H2) configs, got {len(base_3b)}")
    max_l2 = Fraction(0)
    max_h2 = Fraction(0)
    for nv, redges in base_3b:
        pu = exact_p1_subset(nv, 0, redges)
        pw = exact_p1_subset(nv, 1, redges)
        if pw > max_l2:
            max_l2 = pw
        if pu > max_h2:
            max_h2 = pu
    check(max_l2 == Fraction(4303, 9240) and max_l2 < Fraction(617, 1260))
    check(max_h2 == Fraction(121, 280) and max_h2 < Fraction(1123, 2520))

    # --- Subcase (L3): Bowtie hinge u=0 (d(0)=2) with companion w=1 having d(1) >= 4 ---
    max_l3 = Fraction(0)
    for sz3 in (2, 3):
        for r3 in itertools.combinations([2, 3, 4, 5], sz3 - 1):
            e3p = tuple(sorted((1,) + r3))
            if e3p in ((0, 1, 2), (0, 1, 3)):
                continue
            for sz4 in (2, 3):
                for r4 in itertools.combinations([2, 3, 4, 5, 6, 7], sz4 - 1):
                    if (7 in r4) and (6 not in r4):
                        continue
                    e4p = tuple(sorted((1,) + r4))
                    if e4p in ((0, 1, 2), (0, 1, 3), e3p):
                        continue
                    b4 = ((0, 1, 2), (0, 1, 3), e3p, e4p)
                    vs4 = sorted({v for e in b4 for v in e})
                    rm4 = {v: i for i, v in enumerate(vs4)}
                    re4 = [tuple(rm4[v] for v in e) for e in b4]
                    if not valid_core_sub(len(vs4), re4):
                        continue
                    check(2 not in e3p and 2 not in e4p and len(e3p) == 3 and len(e4p) == 3)
                    for szf in (2, 3):
                        for rf in itertools.combinations([1, 3, 4, 5, 6, 7, 8, 9], szf - 1):
                            f1 = tuple(sorted((2,) + rf))
                            if f1 in b4:
                                continue
                            b5 = b4 + (f1,)
                            vs5 = sorted({v for e in b5 for v in e})
                            rm5 = {v: i for i, v in enumerate(vs5)}
                            re5 = [tuple(rm5[v] for v in e) for e in b5]
                            if valid_core_sub(len(vs5), re5):
                                pw5 = exact_p1_subset(len(vs5), rm5[0], re5)
                                if pw5 > max_l3:
                                    max_l3 = pw5
    check(max_l3 == Fraction(1187, 2520) and max_l3 < Fraction(617, 1260))

    # --- Subcase (H1): Non-hinge d(u) = 3: E1=(0,1,2), E2=(0,3,4), E3=(0,5,6) ---
    max_h1 = Fraction(0)
    for sz1 in (2, 3):
        for r1 in itertools.combinations([2, 3, 4, 5, 6, 7, 8], sz1 - 1):
            if (8 in r1) and (7 not in r1):
                continue
            f1 = (1,) + r1
            v_star = next(v for v in (3, 5, 2, 4, 6) if v not in f1)
            for sz2 in (2, 3):
                cands2 = [x for x in [1, 2, 3, 4, 5, 6, 7, 8, 9, 10] if x != v_star]
                for r2 in itertools.combinations(cands2, sz2 - 1):
                    if (10 in r2) and (9 not in r2):
                        continue
                    f2 = (v_star,) + r2
                    edges_h1 = [(0, 1, 2), (0, 3, 4), (0, 5, 6), f1, f2]
                    vs = sorted({v for e in edges_h1 for v in e})
                    rm = {v: i for i, v in enumerate(vs)}
                    re = [tuple(rm[v] for v in e) for e in edges_h1]
                    if valid_core_sub(len(vs), re):
                        pu = exact_p1_subset(len(vs), rm[0], re)
                        if pu > max_h1:
                            max_h1 = pu
    check(max_h1 == Fraction(61, 140) and max_h1 < Fraction(1123, 2520))

    # --- Subcase (H3): Bowtie hinge u=0 (d(0)=3) with companion w=1 having d(1) >= 3 ---
    base_h3: set[tuple[int, tuple[tuple[int, ...], ...]]] = set()

    def gen_h3(edges_so_far: tuple[tuple[int, ...], ...], next_fresh: int) -> None:
        verts = sorted({v for e in edges_so_far for v in e})
        if not valid_core_sub(len(verts), edges_so_far):
            return
        uncov: list[int] = []
        if sum(1 for e in edges_so_far if 1 in e) < 3:
            uncov.append(1)
        for v in (2, 3, 4, 5):
            if sum(1 for e in edges_so_far if v in e) < 2:
                uncov.append(v)
        if uncov:
            v_star = uncov[0]
            existing = [x for x in verts if x not in (0, v_star)]
            pool = existing + [next_fresh, next_fresh + 1]
            for sz in (2, 3):
                for r in itertools.combinations(pool, sz - 1):
                    if (next_fresh + 1 in r) and (next_fresh not in r):
                        continue
                    nf = next_fresh + (1 if next_fresh in r else 0) + (1 if (next_fresh + 1) in r else 0)
                    e_new = tuple(sorted((v_star,) + r))
                    if e_new not in edges_so_far:
                        gen_h3(edges_so_far + (e_new,), nf)
            return
        base_h3.add((len(verts), tuple(sorted(edges_so_far))))

    gen_h3(((0, 1, 2), (0, 1, 3), (0, 4, 5)), 6)
    check(len(base_h3) == 27954, f"Expected 27954 unique sorted base (H3) configs, got {len(base_h3)}")

    twin_A = ((0, 1, 2), (0, 1, 3), (0, 4, 5), (1, 4, 6), (2, 5, 6), (3, 5, 6))
    twin_B = ((0, 1, 2), (0, 1, 3), (0, 4, 5), (1, 5, 6), (2, 4, 6), (3, 4, 6))
    max_non_twin_h3 = Fraction(0)
    twin_hits = 0
    for nv, redges in base_h3:
        pu = exact_p1_subset(nv, 0, redges)
        if redges in (twin_A, twin_B):
            check(nv == 7 and len(redges) == 6 and pu == Fraction(19, 42))
            twin_hits += 1
        else:
            check(pu <= Fraction(557, 1260))
            if pu > max_non_twin_h3:
                max_non_twin_h3 = pu
    check(twin_hits == 2 and max_non_twin_h3 == Fraction(557, 1260))

    max_twin_ext = Fraction(0)
    for base_t in (twin_A, twin_B):
        for v_s in range(1, 7):
            for sz in (2, 3):
                for r in itertools.combinations([x for x in range(1, 9) if x != v_s], sz - 1):
                    if (8 in r) and (7 not in r):
                        continue
                    e7 = tuple(sorted((v_s,) + r))
                    if e7 not in base_t:
                        nv7 = max(7, max(e7) + 1)
                        ext7 = base_t + (e7,)
                        if valid_core_sub(nv7, ext7):
                            pu7 = exact_p1_subset(nv7, 0, ext7)
                            if pu7 > max_twin_ext:
                                max_twin_ext = pu7
    check(max_twin_ext == Fraction(1123, 2520))

    # --- Lemma 1(4): Double-bowtie d(u) = 4: E1=(0,1,2), E2=(0,1,3), E3=(0,4,5), E4=(0,4,6) ---
    max_db4 = Fraction(0)
    for sz in (2, 3):
        for r1 in itertools.combinations([1, 3, 4, 5, 6, 7, 8], sz - 1):
            if (8 in r1) and (7 not in r1):
                continue
            f1 = tuple(sorted((2,) + r1))
            if f1 in ((0, 1, 2), (0, 1, 3), (0, 4, 5), (0, 4, 6)):
                continue
            edges_db = [(0, 1, 2), (0, 1, 3), (0, 4, 5), (0, 4, 6), f1]
            vs = sorted({v for e in edges_db for v in e})
            rm = {v: i for i, v in enumerate(vs)}
            re = [tuple(rm[v] for v in e) for e in edges_db]
            if valid_core_sub(len(vs), re):
                pu = exact_p1_subset(len(vs), rm[0], re)
                if pu > max_db4:
                    max_db4 = pu
    check(max_db4 == Fraction(547, 1260))


# ---------------------------------------------------------------------------
# Unified Unnamed Two-Sided Encoder & Decoder (with R_wb and R_poly!)
# ---------------------------------------------------------------------------


def build_two_sided_system_data(
    U: list[int],
    T: list[int],
    sigma_cyc: list[int],
    side_darts: list[list[int]],
    var_sides: list[tuple[int, int]],
    enforce_n_plus_1: bool = True,
):
    n_darts = len(U)
    n_side = len(side_darts)
    side_of_dart: dict[int, int] = {}
    for u_id, ds in enumerate(side_darts):
        for d in ds:
            check(d not in side_of_dart)
            side_of_dart[d] = u_id

    var_of_side: dict[int, tuple[int, int]] = {}
    for p_idx, (u_pos, u_neg) in enumerate(var_sides):
        check(u_pos != u_neg and u_pos not in var_of_side and u_neg not in var_of_side)
        var_of_side[u_pos] = (p_idx, 1)
        var_of_side[u_neg] = (p_idx, -1)

    u_edges = [(z, U[z]) for z in range(n_darts) if z < U[z]]
    cyc_dart_set: set[int] = set()
    for idx_e, (z, uz) in enumerate(u_edges):
        if sigma_cyc[idx_e]:
            cyc_dart_set.add(z)
            cyc_dart_set.add(uz)

    d_cyc = [sorted(d for d in side_darts[u_id] if d in cyc_dart_set) for u_id in range(n_side)]

    e_adj_edges: list[int] = []
    adj_vars: set[int] = set()
    for idx_e, (z, uz) in enumerate(u_edges):
        if not sigma_cyc[idx_e]:
            continue
        sz = side_of_dart.get(z)
        suz = side_of_dart.get(uz)
        if sz is not None and suz is not None and sz != suz:
            vz = var_of_side.get(sz)
            vuz = var_of_side.get(suz)
            if vz is not None and vuz is not None and vz[0] == vuz[0]:
                p_i = vz[0]
                if p_i not in adj_vars:
                    adj_vars.add(p_i)
                    e_adj_edges.append(idx_e)

    closed_ut = sorted(
        (sorted(c) for c in ut_components(U, T) if len(c) == 6 and all(T[d] != d for d in c) and c[0] in cyc_dart_set),
        key=lambda c: c[0],
    )
    if enforce_n_plus_1:
        n = n_darts // 12
        check(len(cyc_dart_set) == 6 * (n + 1) and len(closed_ut) == n + 1)
        check(sum(len(x) for x in d_cyc) <= 6 * (n + 1))

    C = [U[T[d]] for d in range(n_darts)]
    cyc_triples: list[tuple[list[int], list[tuple[int, int, int, int]], dict[int, int]]] = []
    for comp in closed_ut:
        x0 = comp[0]
        pos_3 = [x0, C[x0], C[C[x0]]]
        vb_recs: list[tuple[int, int, int, int]] = []
        col: dict[int, int] = {}
        for d_plus in pos_3:
            d_minus = T[d_plus]
            s_plus = side_of_dart.get(d_plus)
            s_minus = side_of_dart.get(d_minus)
            if s_plus is not None and s_minus is not None:
                vp = var_of_side.get(s_plus)
                vm = var_of_side.get(s_minus)
                if vp is not None and vm is not None and vp[0] == vm[0] and vp[1] != vm[1]:
                    p_idx, sgn = vp
                    vb_recs.append((p_idx, sgn, d_plus, d_minus))
                    col[p_idx] = col.get(p_idx, 0) + sgn
        col = {k: v for k, v in col.items() if v != 0}
        cyc_triples.append((comp, vb_recs, col))

    return side_of_dart, d_cyc, e_adj_edges, adj_vars, cyc_triples


def find_bootstrap_seed_set(core_v: list[int], core_edges: list[frozenset[int]], budget: int) -> set[int]:
    """Deterministic seed finder on M_core satisfying |S_rand| <= budget when random order succeeds."""
    m = len(core_v)
    if m == 0:
        return set()
    v_to_i = {v: i for i, v in enumerate(core_v)}
    emasks = []
    for e in core_edges:
        mk = 0
        for v in e:
            mk |= 1 << v_to_i[v]
        emasks.append(mk)
    full = (1 << m) - 1

    def eval_perm(perm: list[int]) -> set[int]:
        kn = 0
        sds: set[int] = set()
        for idx in perm:
            bit = 1 << idx
            if kn & bit:
                continue
            sds.add(core_v[idx])
            kn |= bit
            while True:
                add = 0
                for em in emasks:
                    unk = em & ~kn
                    if unk and (unk & (unk - 1)) == 0:
                        add |= unk
                if not add:
                    break
                kn |= add
            if kn == full:
                break
        return sds

    best_s = set(core_v)
    # Deterministic degree-priority and fixed-seed permutations:
    deg_i = [sum(1 for em in emasks if (em >> i) & 1) for i in range(m)]
    cands = [
        sorted(range(m), key=lambda i: (-deg_i[i], i)),
        sorted(range(m), key=lambda i: (deg_i[i], i)),
    ]
    rng = random.Random(24685373 + m)
    for _ in range(96):
        p = list(range(m))
        rng.shuffle(p)
        cands.append(p)
    for perm in cands:
        s = eval_perm(perm)
        if len(s) < len(best_s):
            best_s = s
            if len(best_s) <= budget:
                return best_s

    if m <= 20:
        for k in range(1, min(len(best_s), budget + 1)):
            for comb_i in itertools.combinations(range(m), k):
                kn = 0
                for idx in comb_i:
                    kn |= 1 << idx
                while True:
                    add = 0
                    for em in emasks:
                        unk = em & ~kn
                        if unk and (unk & (unk - 1)) == 0:
                            add |= unk
                    if not add:
                        break
                    kn |= add
                if kn == full:
                    return {core_v[idx] for idx in comb_i}
    return best_s


def build_polygon_splice_solution(
    U: list[int],
    T: list[int],
    side_darts: list[list[int]],
    side_of_dart: dict[int, int],
    var_sides: list[tuple[int, int]],
    core_v: list[int],
    core_col_entries: list[tuple[list[int], list[tuple[int, int, int, int]], dict[int, int]]],
    known_before_core: set[int],
):
    """Build Sasha's actual-dart spliced-polygon recovery on M_core and return (S_poly, poly_rec)."""
    m = len(core_v)
    check(m == len(core_col_entries))
    if m == 0:
        return set(), (0, [], [], [], [])

    core_set = set(core_v)
    columns: list[dict[int, int]] = []
    occurrences: dict[int, list[tuple[int, int, int]]] = {v: [] for v in core_v}
    col_BandDarts: list[set[int]] = []

    for col_idx, (circuit, vb_recs, col_full) in enumerate(core_col_entries):
        c_core = {r: val for r, val in col_full.items() if r in core_set and val != 0}
        check(len(c_core) in (2, 3))
        # Verify every band in circuit is either one of the len(c_core) active core bands or already known!
        x0 = min(circuit)
        cur = x0
        seen_core_rows: set[int] = set()
        b_darts: set[int] = set()
        for _ in range(3):
            a_d, b_d = cur, T[cur]
            b_darts.add(a_d)
            b_darts.add(b_d)
            sa = side_of_dart.get(a_d)
            sb = side_of_dart.get(b_d)
            matched_core = None
            if sa is not None and sb is not None:
                for rv in c_core:
                    if {sa, sb} == set(var_sides[rv]):
                        matched_core = rv
                        break
            if matched_core is not None:
                check(matched_core not in seen_core_rows)
                seen_core_rows.add(matched_core)
                sgn = 1 if sa == var_sides[matched_core][0] else -1
                check(c_core[matched_core] == sgn)
                occurrences[matched_core].append((col_idx, a_d, b_d))
            else:
                # Must be already known before core (never a peeled row or unknown!):
                if sa is not None:
                    for p_all, pr_all in enumerate(var_sides):
                        if sa in pr_all:
                            check(p_all in known_before_core, "2-row core column touched unknown non-core band")
            cur = U[b_d]
        check(cur == x0 and seen_core_rows == set(c_core.keys()))
        columns.append(c_core)
        col_BandDarts.append(b_darts)

    high_vars = sorted(v for v in core_v if len(occurrences[v]) >= 3)
    low_vars = sorted(v for v in core_v if len(occurrences[v]) == 2)
    check(len(high_vars) + len(low_vars) == m)

    # Spanning forest on degree-2 rows:
    roots = list(range(m))

    def find_root(x: int) -> int:
        while roots[x] != x:
            x = roots[x]
        return x

    sign_edges: dict[int, list[tuple[int, int]]] = defaultdict(list)
    splices: dict[int, int] = {}
    chord_rows: list[tuple[int, int]] = []  # (row_v, root_id_snapshot)
    raw_chords: list[int] = []

    for rv in low_vars:
        (i, a1, b1), (j, a2, b2) = occurrences[rv]
        if find_root(i) == find_root(j):
            raw_chords.append(rv)
            continue
        roots[find_root(i)] = find_root(j)
        rel = -columns[i][rv] * columns[j][rv]
        sign_edges[i].append((j, rel))
        sign_edges[j].append((i, rel))
        for dx in (a1, b1):
            matches = [dy for dy in (a2, b2) if side_of_dart[dy] == side_of_dart[dx]]
            check(len(matches) == 1)
            dy = matches[0]
            splices[dx], splices[dy] = dy, dx

    comps_by_root: dict[int, list[int]] = defaultdict(list)
    signs: dict[int, int] = {}
    for i in range(m):
        comps_by_root[find_root(i)].append(i)
        if i not in signs:
            signs[i] = 1
            q = [i]
            for j in q:
                for k, rel in sign_edges[j]:
                    if k not in signs:
                        signs[k] = signs[j] * rel
                        q.append(k)

    # Trace raw spliced boundary of each component and classify tree vs chord polygons:
    var_of_side_core = {s: rv for rv in core_v for s in var_sides[rv]}
    tree_polys: list[tuple[list[tuple[int, int, int]], dict[int, int]]] = []
    chord_polys: list[tuple[int, list[tuple[int, int, int]], dict[int, int]]] = []

    chords_by_root: dict[int, list[int]] = defaultdict(list)
    for rv in raw_chords:
        (i, _, _), (j, _, _) = occurrences[rv]
        r_id = find_root(i)
        check(r_id == find_root(j))
        val = signs[i] * columns[i][rv] + signs[j] * columns[j][rv]
        check(abs(val) in (0, 2))
        if abs(val) == 2:
            chords_by_root[r_id].append(rv)
        else:
            # Cannot vanish in a nonsingular core (would give a linear dependence on low rows!):
            raise RuntimeError("Zero-sum degree-2 cycle inside nonsingular reduced core")

    for r_id, comp in sorted(comps_by_root.items()):
        comp_darts = set().union(*(col_BandDarts[i] for i in comp))
        start_d = min(comp_darts)
        x = start_d
        vis_d: set[int] = set()
        boundary: list[tuple[int, int, int]] = []
        signed_vec: dict[int, int] = Counter()
        while x not in vis_d:
            y = splices[x] if x in splices else T[x]
            check(y not in vis_d and x in comp_darts and y in comp_darts)
            vis_d.add(x)
            vis_d.add(y)
            if x not in splices:
                sd = side_of_dart.get(x)
                rv = var_of_side_core.get(sd) if sd is not None else None
                if rv is not None:
                    sgn = 1 if sd == var_sides[rv][0] else -1
                    signed_vec[rv] = signed_vec.get(rv, 0) + sgn
                    boundary.append((rv, x, y))
            x = U[y]
        check(x == start_d and vis_d == comp_darts)
        expected = {rv: sum(signs[i] * columns[i].get(rv, 0) for i in comp) for rv in core_v}
        check(
            any(all(signed_vec.get(rv, 0) == ori * expected[rv] for rv in core_v) for ori in (-1, 1)),
            "Raw polygon signed sum differed from signed column combination",
        )
        c_list = chords_by_root[r_id]
        check(len(c_list) <= 1)
        if not c_list:
            tree_polys.append((boundary, signed_vec))
        else:
            chord_polys.append((c_list[0], boundary, signed_vec))

    h = len(high_vars)
    check(len(tree_polys) == h, f"Expected {h} tree polygons, got {len(tree_polys)}")

    # Match every high variable i in H to a distinct tree polygon P_i with nonzero signed entry:
    # Since the h x h projected matrix on high_vars is nonsingular over Q, a matching with nonzero entries exists!
    adj_match: dict[int, list[int]] = {
        hi_idx: [p_idx for p_idx in range(h) if tree_polys[p_idx][1].get(hv, 0) != 0]
        for hi_idx, hv in enumerate(high_vars)
    }
    match_poly_to_hi: dict[int, int] = {}

    def aug(u_i: int, seen_p: set[int]) -> bool:
        for p_i in adj_match[u_i]:
            if p_i not in seen_p:
                seen_p.add(p_i)
                if p_i not in match_poly_to_hi or aug(match_poly_to_hi[p_i], seen_p):
                    match_poly_to_hi[p_i] = u_i
                    return True
        return False

    for hi_idx in range(h):
        check(aug(hi_idx, set()), "Projected high-variable polygon matrix failed Hall matching")
    poly_of_hi = {u_i: p_i for p_i, u_i in match_poly_to_hi.items()}

    # Raw high-variable visit sets Q_i:
    high_set = set(high_vars)
    Q_sets: dict[int, set[int]] = {}
    for hi_idx, hv in enumerate(high_vars):
        bnd, _ = tree_polys[poly_of_hi[hi_idx]]
        qi = {rv for rv, _, _ in bnd if rv in high_set}
        check(hv in qi)
        Q_sets[hv] = qi

    # Verify Cauchy-Schwarz expectation >= sum_{hv in H} 1 / d(hv) and pick an order attaining it:
    if h > 0:
        weights = {hv: Fraction(1, len(occurrences[hv]) ** 2) for hv in high_vars}
        exp_succ = sum((weights[hv] / sum(weights[a] for a in Q_sets[hv]) for hv in high_vars), Fraction(0))
        target_lb = sum((Fraction(1, len(occurrences[hv])) for hv in high_vars), Fraction(0))
        check(exp_succ >= target_lb)
        need_succ = (target_lb.numerator + target_lb.denominator - 1) // target_lb.denominator
    else:
        need_succ = 0

    def successes_for_order(ord_h: list[int]) -> set[int]:
        pos = {hv: idx for idx, hv in enumerate(ord_h)}
        return {hv for hv in ord_h if all(pos[a] <= pos[hv] for a in Q_sets[hv])}

    best_succ: set[int] = set()
    if h > 0:
        # Greedy reverse elimination (peel hv minimizing occurrences in remaining Q_sets) + deterministic shuffles:
        rem_h = set(high_vars)
        rev_ord: list[int] = []
        while rem_h:
            # If any hv has Q_sets[hv] <= rem_h? Wait: hv is LAST in Q_sets[hv] iff Q_sets[hv] <= placed_prefix!
            # Placing from the END (largest pos first): hv placed at the end succeeds iff Q_sets[hv] <= rem_h!
            cands_ok = [hv for hv in sorted(rem_h) if Q_sets[hv] <= rem_h]
            if cands_ok:
                pick = min(cands_ok, key=lambda x: (sum(1 for y in rem_h if y != x and x in Q_sets[y]), len(occurrences[x]), x))
            else:
                pick = max(sorted(rem_h), key=lambda x: (sum(1 for y in rem_h if x in Q_sets[y]), len(occurrences[x]), -x))
            rev_ord.append(pick)
            rem_h.remove(pick)
        greedy_ord = list(reversed(rev_ord))
        best_succ = successes_for_order(greedy_ord)

        rng = random.Random(53732468 + h)
        for _ in range(128):
            if len(best_succ) >= need_succ:
                break
            cand_o = list(high_vars)
            rng.shuffle(cand_o)
            sc = successes_for_order(cand_o)
            if len(sc) > len(best_succ):
                best_succ = sc
        if len(best_succ) < need_succ and h <= 9:
            for perm_o in itertools.permutations(high_vars):
                sc = successes_for_order(list(perm_o))
                if len(sc) >= need_succ:
                    best_succ = sc
                    break
        check(len(best_succ) >= need_succ, f"Failed to find polygon order with >= {need_succ} successes")

    s_poly = set(high_vars) - best_succ

    # Extract actual-dart interval marks (S_spl, S_start, S_term, S_mate) for every successful hv and chord:
    def find_opposite_side_gap(pivot_v: int, bnd: list[tuple[int, int, int]]) -> tuple[int, int, int]:
        starts = [d for rv, a_d, b_d in bnd if rv == pivot_v for d in (a_d, b_d)]
        starts_set = set(starts)
        for st_d in starts:
            x = U[st_d]
            vis_g: set[int] = set()
            while x not in starts_set:
                check(x not in vis_g)
                vis_g.add(x)
                y = splices[x] if x in splices else T[x]
                x = U[y]
            if side_of_dart[st_d] != side_of_dart[x]:
                return st_d, x, T[st_d]
        raise RuntimeError("Nonzero-coefficient polygon pivot lacked an opposite-side boundary gap")

    S_spl = sorted(splices.keys())
    S_start_list: list[int] = []
    S_term_list: list[int] = []
    S_mate_list: list[int] = []

    for hv in sorted(best_succ):
        bnd, _ = tree_polys[poly_of_hi[high_vars.index(hv)]]
        st_d, tm_d, mt_d = find_opposite_side_gap(hv, bnd)
        S_start_list.append(st_d)
        S_term_list.append(tm_d)
        S_mate_list.append(mt_d)

    for chord_v, bnd, _ in chord_polys:
        st_d, tm_d, mt_d = find_opposite_side_gap(chord_v, bnd)
        S_start_list.append(st_d)
        S_term_list.append(tm_d)
        S_mate_list.append(mt_d)

    check(len(S_start_list) == len(set(S_start_list)))
    check(len(S_term_list) == len(set(S_term_list)))
    check(len(S_mate_list) == len(set(S_mate_list)))
    # Also verify each terminal side receives at most ONE mate mark:
    mate_sides = [side_of_dart[d] for d in S_mate_list]
    check(len(mate_sides) == len(set(mate_sides)), "Multiple mate marks landed on the same terminal side")

    poly_rec = (1, S_spl, sorted(S_start_list), sorted(S_term_list), sorted(S_mate_list))
    return s_poly, poly_rec


def reduce_two_sided_system_round5(
    U: list[int],
    T: list[int],
    sigma_cyc: list[int],
    side_darts: list[list[int]],
    var_sides: list[tuple[int, int]],
    over_f2: bool,
    need_wb_mate: bool = True,
    prefer_poly_on_tie: bool = False,
    enforce_map_caps: bool = True,
    branch_hits: set[str] | None = None,
):
    """
    Execute Theorem 1(2) with provisional-minor 1-for-4 exceptional wing-pair signed cycles (R_wb)
    and actual-dart spliced polygons (R_poly), verifying s_glob <= floor(2468 * M / 5373).
    """
    n_darts = len(U)
    n = n_darts // 12
    M = len(var_sides)
    n_side = len(side_darts)
    if enforce_map_caps:
        check(M <= n + 1 and n_side <= 2 * n + 2)

    side_of_dart, d_cyc, e_adj_edges, adj_vars, cyc_triples = build_two_sided_system_data(
        U, T, sigma_cyc, side_darts, var_sides, enforce_n_plus_1=enforce_map_caps
    )
    all_cols = [col for _, _, col in cyc_triples]
    if over_f2:
        check(len(rank_f2_cols(list(range(M)), all_cols)) == M, "M_V lacks full F_2-rank M")
    else:
        check(len(rank_q_cols(list(range(M)), all_cols)) == M, "M_V lacks full Q-rank M")

    var_of_side = {s: p_idx for p_idx, pr in enumerate(var_sides) for s in pr}

    def close_1unk(k_in: set[int]) -> set[int]:
        k_set = set(k_in)
        ch = True
        while ch:
            ch = False
            for _, vb_recs, _ in cyc_triples:
                unk = [p for p, _, _, _ in vb_recs if p not in k_set]
                if len(unk) == 1:
                    k_set.add(unk[0])
                    ch = True
        return k_set

    def is_known_dart(d: int, cur_known: set[int]) -> bool:
        sd = side_of_dart.get(d)
        if sd is None or sd not in var_of_side:
            return True
        return var_of_side[sd] in cur_known

    def find_static_partner_slots(p_anc: int, p_loc: int) -> tuple[int, int] | None:
        ua, ub = var_sides[p_anc]
        la, lb = var_sides[p_loc]
        comb_d = d_cyc[ua] + d_cyc[ub]
        i_la = next((idx for idx, d in enumerate(comb_d) if side_of_dart.get(U[d]) == la), None)
        i_lb = next((idx for idx, d in enumerate(comb_d) if side_of_dart.get(U[d]) == lb), None)
        if i_la is not None and i_lb is not None and i_la != i_lb:
            return (min(i_la, i_lb), max(i_la, i_lb))
        return None

    known = close_1unk(adj_vars)
    h2_map: dict[int, tuple[int, int]] = {}
    h4_map: dict[int, tuple[int, int, int]] = {}
    global_seeds: set[int] = set()
    h68_map: dict[int, tuple[int, int, int]] = {}

    wb_starts: set[int] = set()
    wb_ends: set[int] = set()
    wb_ptr_by_side: dict[int, int] = {}
    wb_mates: set[int] = set()

    r0_steps = 0
    r1_steps = 0
    r2_steps = 0
    terminal_peeled_minor: tuple[set[int], list[tuple[int, dict[int, int]]], bool] | None = None

    while True:
        rem = sorted(set(range(M)) - known)
        if not rem:
            break
        rem_set = set(rem)
        acted = False

        # (A) 0-seed H_2: unique self-touching bridge target
        bridge_targets: dict[int, set[int]] = {}
        bridge_triple_of: dict[tuple[int, int], list[tuple[int, int, int, int]]] = {}
        for _, vb_recs, col in cyc_triples:
            if len(vb_recs) == 3:
                ps = [p for p, _, _, _ in vb_recs]
                if len(set(ps)) == 2:
                    pi = [p for p in set(ps) if ps.count(p) == 2][0]
                    pj = [p for p in set(ps) if ps.count(p) == 1][0]
                    if pi in rem_set and pj in rem_set:
                        check(col.get(pi, 0) == 0 and abs(col.get(pj, 0)) == 1)
                        bridge_targets.setdefault(pi, set()).add(pj)
                        bridge_triple_of.setdefault((pi, pj), vb_recs)

        for pi in sorted(bridge_targets.keys()):
            if len(bridge_targets[pi]) == 1:
                pj = next(iter(bridge_targets[pi]))
                vb_recs = bridge_triple_of[(pi, pj)]
                pj_rec = [rec for rec in vb_recs if rec[0] == pj][0]
                d1, d2 = U[pj_rec[2]], U[pj_rec[3]]
                u_opp = side_of_dart[d1]
                check(side_of_dart[d2] == u_opp and u_opp in var_sides[pi] and u_opp not in h2_map)
                i1, i2 = sorted((d_cyc[u_opp].index(d1), d_cyc[u_opp].index(d2)))
                h2_map[u_opp] = (i1, i2)
                known = close_1unk(known | {pj})
                if branch_hits is not None:
                    branch_hits.add("loc_H2")
                acted = True
                break
        if acted:
            continue

        # (B) 0-seed H_4 (over Q): rank-2 mixed pair {x, y}
        if not over_f2:
            mixed_by_pair: dict[tuple[int, int], list[dict[int, int]]] = {}
            for _, vb_recs, col in cyc_triples:
                rem_supp = sorted(p for p in rem if col.get(p, 0) != 0)
                if len(rem_supp) == 2:
                    unk_bands = [rec for rec in vb_recs if rec[0] in rem_set]
                    if len(unk_bands) == 2 and len({rec[0] for rec in unk_bands}) == 2:
                        mixed_by_pair.setdefault((rem_supp[0], rem_supp[1]), []).append(col)
            for (vx, vy), c_list in sorted(mixed_by_pair.items()):
                if any(abs(c1[vx] * c2[vy] - c1[vy] * c2[vx]) == 2 for c1, c2 in itertools.combinations(c_list, 2)):
                    cand_sides = [var_sides[vx][0], var_sides[vx][1], var_sides[vy][0], var_sides[vy][1]]
                    u_star = min(cand_sides, key=lambda u_s: (len(d_cyc[u_s]), u_s))
                    target_v = vy if u_star in var_sides[vx] else vx
                    ta, tb = var_sides[target_v]
                    slot_a: int | None = None
                    slot_b: int | None = None
                    for idx_d, d in enumerate(d_cyc[u_star]):
                        ud = U[d]
                        s_dir = side_of_dart.get(ud)
                        if s_dir == ta and slot_a is None:
                            slot_a = 2 * idx_d
                        elif s_dir == tb and slot_b is None:
                            slot_b = 2 * idx_d
                        if is_known_dart(ud, known) and T[ud] != ud:
                            s_rel = side_of_dart.get(U[T[ud]])
                            if s_rel == ta and slot_a is None:
                                slot_a = 2 * idx_d + 1
                            elif s_rel == tb and slot_b is None:
                                slot_b = 2 * idx_d + 1
                    check(slot_a is not None and slot_b is not None and slot_a != slot_b)
                    s_lo, s_hi = sorted((int(slot_a), int(slot_b)))
                    check(u_star not in h4_map)
                    h4_map[u_star] = (s_lo, s_hi, target_v)
                    known = close_1unk(known | {target_v})
                    check(vx in known and vy in known)
                    if branch_hits is not None:
                        branch_hits.add("loc_H4")
                    acted = True
                    break
            if acted:
                continue

        # (C1) 1-seed Rule G1:
        for z in rem:
            cl_z = close_1unk(known | {z})
            if len(cl_z) - len(known) >= 3:
                global_seeds.add(z)
                known = cl_z
                r1_steps += 1
                if branch_hits is not None:
                    branch_hits.add("step_G1")
                acted = True
                break
        if acted:
            continue

        w3_by_supp: dict[tuple[int, int, int], list[dict[int, int]]] = {}
        for _, _, col in cyc_triples:
            rs = tuple(sorted(p for p in rem if col.get(p, 0) != 0))
            if len(rs) == 3:
                w3_by_supp.setdefault(rs, []).append(col)

        # (C2) 1-seed H_6 (over Q):
        if not over_f2:
            for t_supp, c_list in sorted(w3_by_supp.items()):
                if len(c_list) >= 2 and len(rank_q_cols(list(t_supp), c_list)) >= 2:
                    chosen_h6 = None
                    for p_anc in t_supp:
                        for p_loc in t_supp:
                            if p_loc != p_anc:
                                sl = find_static_partner_slots(p_anc, p_loc)
                                if sl is not None:
                                    chosen_h6 = (p_anc, p_loc, sl)
                                    break
                        if chosen_h6 is not None:
                            break
                    check(chosen_h6 is not None)
                    if chosen_h6 is not None:
                        p_anc, p_loc, (i1, i2) = chosen_h6
                        global_seeds.add(p_anc)
                        h68_map[p_anc] = (i1, i2, p_loc)
                        known = close_1unk(known | {p_anc, p_loc})
                        r1_steps += 1
                        if branch_hits is not None:
                            branch_hits.add("loc_H6")
                        acted = True
                        break
            if acted:
                continue

        # (C3) 1-seed H_8(a):
        distinct_w3 = sorted(w3_by_supp.keys())
        w3_set = set(distinct_w3)
        cand_q4: set[tuple[int, int, int, int]] = set()
        for i in range(len(distinct_w3)):
            for j in range(i + 1, len(distinct_w3)):
                un = sorted(set(distinct_w3[i]) | set(distinct_w3[j]))
                if len(un) == 4:
                    qt = (un[0], un[1], un[2], un[3])
                    if sum(1 for sub3 in itertools.combinations(qt, 3) if sub3 in w3_set) >= 3:
                        cand_q4.add(qt)
        for qt in sorted(cand_q4):
            chosen_h8a = None
            for p_anc in qt:
                for p_loc in qt:
                    if p_loc != p_anc:
                        sl = find_static_partner_slots(p_anc, p_loc)
                        if sl is not None:
                            chosen_h8a = (p_anc, p_loc, sl)
                            break
                if chosen_h8a is not None:
                    break
            check(chosen_h8a is not None)
            if chosen_h8a is not None:
                p_anc, p_loc, (i1, i2) = chosen_h8a
                global_seeds.add(p_anc)
                h68_map[p_anc] = (i1, i2, p_loc)
                known = close_1unk(known | {p_anc, p_loc})
                r0_steps += 1
                if branch_hits is not None:
                    branch_hits.add("loc_H8a")
                acted = True
                break
        if acted:
            continue

        # (C4) 1-seed H_8(b) (over Q): opposite-sign bowtie
        if not over_f2:
            for i in range(len(distinct_w3)):
                for j in range(i + 1, len(distinct_w3)):
                    t1, t2 = distinct_w3[i], distinct_w3[j]
                    sh = sorted(set(t1) & set(t2))
                    if len(sh) == 2:
                        p0, p1 = sh[0], sh[1]
                        c1, c2 = w3_by_supp[t1][0], w3_by_supp[t2][0]
                        if abs(c1[p0] * c2[p1] - c1[p1] * c2[p0]) == 2:
                            sl01 = find_static_partner_slots(p0, p1)
                            sl10 = find_static_partner_slots(p1, p0)
                            check(sl01 is not None or sl10 is not None)
                            if sl01 is not None:
                                p_anc, p_loc, (i1, i2) = p0, p1, sl01
                            else:
                                p_anc, p_loc, (i1, i2) = p1, p0, (sl10 if sl10 is not None else (0, 0))
                            global_seeds.add(p_anc)
                            h68_map[p_anc] = (i1, i2, p_loc)
                            known = close_1unk(known | {p_anc, p_loc})
                            r0_steps += 1
                            if branch_hits is not None:
                                branch_hits.add("loc_H8b")
                            acted = True
                            break
                if acted:
                    break
            if acted:
                continue

        # (D) 2-seed (>= 5-variable) Rule G2:
        for z1, z2 in itertools.combinations(rem, 2):
            cl_2 = close_1unk(known | {z1, z2})
            if len(cl_2) - len(known) >= 5:
                global_seeds.add(z1)
                global_seeds.add(z2)
                known = cl_2
                r2_steps += 1
                if branch_hits is not None:
                    branch_hits.add("step_G2")
                acted = True
                break
        if acted:
            continue

        # (E) Provisional minor inspection & 1-for-4 exceptional wing-pair signed-cycle step:
        rem_entries: list[tuple[int, dict[int, int]]] = []
        for c_i, (_, _, col) in enumerate(cyc_triples):
            rc = {r: v for r, v in col.items() if r in rem_set and v != 0}
            if rc:
                rem_entries.append((c_i, rc))
        rem_only_cols = [rc for _, rc in rem_entries]
        b_idxs = rank_f2_cols(rem, rem_only_cols) if over_f2 else rank_q_cols(rem, rem_only_cols)
        check(len(b_idxs) == len(rem))
        prov_rows = set(rem)
        prov_cols = [(rem_entries[bi][0], dict(rem_entries[bi][1])) for bi in b_idxs]
        peeled_any = False
        peeling = True
        while peeling and prov_rows:
            peeling = False
            for rv in sorted(prov_rows):
                inc = [idx for idx, (_, c) in enumerate(prov_cols) if c.get(rv, 0) != 0]
                check(len(inc) >= 1)
                if len(inc) == 1:
                    prov_rows.remove(rv)
                    prov_cols.pop(inc[0])
                    for _, c in prov_cols:
                        c.pop(rv, None)
                    peeling = True
                    peeled_any = True
                    break

        # Search provisional core for bowtie {u, w, y1}, {u, w, y2} + wing pair {y1, y2}:
        prov_w2 = {frozenset(c.keys()): ci_orig for ci_orig, c in prov_cols if len(c) == 2}
        prov_w3 = [(frozenset(c.keys()), ci_orig, c) for ci_orig, c in prov_cols if len(c) == 3]
        found_wb = None
        for i in range(len(prov_w3)):
            for j in range(i + 1, len(prov_w3)):
                s1, ci1, _ = prov_w3[i]
                s2, ci2, _ = prov_w3[j]
                inter = s1 & s2
                if len(inter) == 2:
                    wings = (s1 | s2) - inter
                    if wings in prov_w2:
                        u_h, w_h = sorted(inter)
                        y1, y2 = sorted(wings)
                        # Match ci1 to {u_h, w_h, y1} and ci2 to {u_h, w_h, y2}:
                        if y1 not in s1:
                            ci1, ci2 = ci2, ci1
                        found_wb = (u_h, w_h, y1, y2, ci1, prov_w2[wings], ci2)
                        break
            if found_wb is not None:
                break

        if found_wb is not None:
            check(not over_f2, "Exceptional wing-pair bowtie cannot be nonsingular over F_2")
            u_h, w_h, y1, y2, ci_e1, ci_wing, ci_e2 = found_wb
            global_seeds.add(u_h)
            known_with_u = known | {u_h}
            # Trace 3-step signed path w_h -> y1 -> y2 -> w_h starting at var_sides[w_h][0]:
            start_side = var_sides[w_h][0]
            cur_side = start_side
            step_specs = [(w_h, y1, ci_e1), (y1, y2, ci_wing), (y2, w_h, ci_e2)]
            for src_v, dst_v, ci_step in step_specs:
                circuit_s, _, _ = cyc_triples[ci_step]
                opts = []
                for idx_d, d in enumerate(d_cyc[cur_side]):
                    if d not in circuit_s:
                        continue
                    ud = U[d]
                    s_dir = side_of_dart.get(ud)
                    if s_dir in var_sides[dst_v]:
                        opts.append((2 * idx_d, s_dir))
                    if is_known_dart(ud, known_with_u) and T[ud] != ud:
                        s_rel = side_of_dart.get(U[T[ud]])
                        if s_rel in var_sides[dst_v]:
                            opts.append((2 * idx_d + 1, s_rel))
                check(len(opts) == 1, f"Expected unique direct/relay step on signed triangle, got {len(opts)}")
                slot_code, next_side = opts[0]
                check(cur_side not in wb_ptr_by_side)
                wb_ptr_by_side[cur_side] = slot_code
                cur_side = next_side

            check(cur_side == var_sides[w_h][1] and cur_side != start_side, "Signed wing-pair triangle failed to invert side")
            check(start_side not in wb_starts and cur_side not in wb_ends)
            wb_starts.add(start_side)
            wb_ends.add(cur_side)
            if need_wb_mate:
                mate_d = T[side_darts[start_side][0]]
                check(side_of_dart.get(mate_d) == cur_side and mate_d not in wb_mates)
                wb_mates.add(mate_d)

            cl_after = close_1unk(known | {u_h, w_h})
            check({u_h, w_h, y1, y2} <= cl_after and len(cl_after) - len(known) >= 4)
            known = cl_after
            r0_steps += 1
            if branch_hits is not None:
                branch_hits.add("step_wing_bowtie_Q")
            acted = True
            continue

        # Reuse this exact inspected minor and its committed degree-1 peels as the terminal minor:
        terminal_peeled_minor = (prov_rows, prov_cols, peeled_any)
        break

    # Final reduced system U_rem -> committed 0-seed degree-1 peeling on that inspected minor -> M_core!
    u_rem = sorted(set(range(M)) - known)
    check(len(u_rem) <= M - 4 * r0_steps - 3 * r1_steps - 5 * r2_steps)
    known_before_core = set(known)
    poly_rec = (0, [], [], [], [])

    if u_rem:
        check(terminal_peeled_minor is not None)
        alive_rows, alive_cols, did_peel = terminal_peeled_minor  # type: ignore[misc]
        if did_peel and branch_hits is not None:
            branch_hits.add("peel_deg1")

        if alive_rows:
            core_v = sorted(alive_rows)
            m_core = len(core_v)
            # Proposition 1 minimum core size verification!
            check(m_core >= 8 if over_f2 else m_core >= 7, f"Impossible reduced core size m={m_core} (over_f2={over_f2})")
            v_map = {v: i for i, v in enumerate(core_v)}
            norm_edges = [tuple(sorted(v_map[k] for k, val in c.items() if val != 0)) for _, c in alive_cols]
            check(valid_core_sub(m_core, norm_edges), "Final M_core violated (C1)-(C3)")

            core_col_entries = [cyc_triples[ci_orig] for ci_orig, _ in alive_cols]
            s_poly, cand_poly_rec = build_polygon_splice_solution(
                U, T, side_darts, side_of_dart, var_sides, core_v, core_col_entries, known_before_core
            )
            core_budget = (2468 * m_core) // 5373
            s_rand = find_bootstrap_seed_set(
                core_v, [frozenset(c.keys()) for _, c in alive_cols], core_budget
            )
            check(
                min(len(s_rand), len(s_poly)) <= core_budget,
                f"Core seed min({len(s_rand)}, {len(s_poly)}) exceeded floor(2468*{m_core}/5373)={core_budget}",
            )

            use_poly_branch = (len(s_poly) < len(s_rand)) or (prefer_poly_on_tie and len(s_poly) <= core_budget)
            if use_poly_branch:
                global_seeds.update(s_poly)
                poly_rec = cand_poly_rec
                if branch_hits is not None:
                    branch_hits.add("core_poly_splice")
            else:
                global_seeds.update(s_rand)
                poly_rec = (0, [], [], [], [])
                if branch_hits is not None:
                    branch_hits.add("core_random_order")

        # Note: when poly_rec[0] == 1, closure uses the polygon & chord gaps + 1-unk propagation!
        if poly_rec[0] == 0:
            known = close_1unk(known | global_seeds)
        else:
            # All core variables close via s_poly + polygon/chord traces + forest leaves, then peeled rows close!
            known = close_1unk(known | global_seeds | alive_rows)

    check(known == set(range(M)), "Theorem 1(2) failed to close all variables")
    check(len(global_seeds) <= (2468 * M) // 5373)
    check(not (global_seeds & adj_vars))

    # Pack unnamed records loc_rec, wb_rec, poly_rec:
    F_H2 = sorted(h2_map.keys())
    S_H2: list[int] = []
    off_h2 = 0
    for u_s in F_H2:
        i1, i2 = h2_map[u_s]
        S_H2.extend([off_h2 + i1, off_h2 + i2])
        off_h2 += len(d_cyc[u_s])

    F_H4 = sorted(h4_map.keys())
    S_H4: list[int] = []
    off_h4_len = 0
    h4_targets_by_u: dict[int, int] = {}
    for u_s in F_H4:
        sl1, sl2, tv = h4_map[u_s]
        S_H4.extend([off_h4_len + sl1, off_h4_len + sl2])
        off_h4_len += 2 * len(d_cyc[u_s])
        h4_targets_by_u[u_s] = tv

    seeds_ordered = sorted(global_seeds, key=lambda p_i: min(var_sides[p_i]))
    alpha_loc: list[int] = []
    S_H68: list[int] = []
    off_h68_len = 0
    h68_targets_by_anc: dict[int, int] = {}
    for p_i in seeds_ordered:
        if p_i in h68_map:
            alpha_loc.append(1)
            i1, i2, p_loc = h68_map[p_i]
            ua, ub = var_sides[p_i]
            S_H68.extend([off_h68_len + i1, off_h68_len + i2])
            off_h68_len += len(d_cyc[ua]) + len(d_cyc[ub])
            h68_targets_by_anc[p_i] = p_loc
        else:
            alpha_loc.append(0)

    # Pack R_wb = (F_wb_start, F_wb_end, S_wb_ptr, S_wb_mate) across ALL sides u_id in 0..n_side-1:
    F_wb_start = sorted(wb_starts)
    F_wb_end = sorted(wb_ends)
    S_wb_ptr: list[int] = []
    off_wb = 0
    for u_id in range(n_side):
        if u_id in wb_ptr_by_side:
            S_wb_ptr.append(off_wb + wb_ptr_by_side[u_id])
        off_wb += 2 * len(d_cyc[u_id])
    S_wb_mate = sorted(wb_mates)
    if over_f2:
        check(not F_wb_start and not F_wb_end and not S_wb_ptr and not S_wb_mate)

    if enforce_map_caps:
        check(off_h2 <= 6 * n + 6 and off_h4_len <= 3 * n + 3 and off_h68_len <= 6 * n + 6)
        check(off_wb <= 12 * n + 12 and len(S_wb_mate) <= n_darts)

    loc_rec = (F_H2, S_H2, F_H4, S_H4, alpha_loc, S_H68)
    wb_rec = (F_wb_start, F_wb_end, S_wb_ptr, S_wb_mate)
    return e_adj_edges, seeds_ordered, loc_rec, wb_rec, poly_rec, h4_targets_by_u, h68_targets_by_anc


def replay_unnamed_confluent_closure(
    U: list[int],
    T_rec: list[int | None],
    u_edges: list[tuple[int, int]],
    sigma_cyc: list[int],
    side_darts: list[list[int]],
    side_of_dart: dict[int, int],
    d_cyc: list[list[int]],
    pending_h4: list[tuple[int, int, int, int | None]],
    wb_rec: tuple[list[int], list[int], list[int], list[int]],
    poly_rec: tuple[int, list[int], list[int], list[int], list[int]],
    install_from_dart_pair,
    install_from_sides_and_opt_offset,
    need_wb_mate: bool = True,
) -> None:
    """
    Shared unnamed confluent propagation & retry loop replaying:
      1. 1-unknown-band propagation on sigma_cyc circuits;
      2. Dynamic H_4 relay anchors;
      3. R_wb exceptional wing-pair signed-cycle paths;
      4. R_poly actual-dart spliced-polygon `decode_gap` traces.
    Receives NO variable names, NO column matrices, and NO tree/polygon lists!
    """
    n_side = len(side_darts)
    F_wb_start, F_wb_end, S_wb_ptr, S_wb_mate = wb_rec
    wb_ptr_set = set(S_wb_ptr)
    wb_out: dict[int, int] = {}
    off_wb = 0
    for u_id in range(n_side):
        L2 = 2 * len(d_cyc[u_id])
        picks = [i for i in range(L2) if (off_wb + i) in wb_ptr_set]
        check(len(picks) <= 1)
        if picks:
            wb_out[u_id] = picks[0]
        off_wb += L2
    wb_end_set = set(F_wb_end)
    wb_mate_by_side: dict[int, int] = {}
    for md in S_wb_mate:
        sd = side_of_dart[md]
        check(sd not in wb_mate_by_side)
        wb_mate_by_side[sd] = md
    done_wb = {s: False for s in F_wb_start}

    use_poly, S_spl, S_start, S_term, S_mate = poly_rec
    splices: dict[int, int] = {}
    term_set: set[int] = set()
    mate_by_side: dict[int, int] = {}
    done_poly: dict[int, bool] = {}
    if use_poly == 1:
        spl_by_side: dict[int, list[int]] = defaultdict(list)
        for d in S_spl:
            spl_by_side[side_of_dart[d]].append(d)
        for s_id, ds in spl_by_side.items():
            check(len(ds) == 2, f"Expected 2 splice darts on side {s_id}, got {len(ds)}")
            splices[ds[0]], splices[ds[1]] = ds[1], ds[0]
        term_set = set(S_term)
        for md in S_mate:
            sd = side_of_dart[md]
            check(sd not in mate_by_side)
            mate_by_side[sd] = md
        done_poly = {st_d: False for st_d in S_start}

    fired_h4 = [False] * len(pending_h4)
    changed = True
    while changed:
        changed = False

        # 1. 1-unknown-band triangle propagation:
        for idx_e, (z, uz) in enumerate(u_edges):
            if sigma_cyc[idx_e] and T_rec[z] is not None and T_rec[uz] is not None:
                dx, dy = U[int(T_rec[z])], U[int(T_rec[uz])]
                if install_from_dart_pair(dx, dy):
                    changed = True

        # 2. Dynamic H_4 relay anchors:
        for idx_h4, (u_s, sl1, sl2, opt_off) in enumerate(pending_h4):
            if fired_h4[idx_h4]:
                continue
            s_out: list[int] = []
            ready = True
            for sl in (sl1, sl2):
                d = d_cyc[u_s][sl // 2]
                if sl % 2 == 0:
                    s_out.append(side_of_dart[U[d]])
                else:
                    tud = T_rec[U[d]]
                    if tud is None:
                        ready = False
                        break
                    s_out.append(side_of_dart[U[int(tud)]])
            if ready:
                fired_h4[idx_h4] = True
                if install_from_sides_and_opt_offset(s_out[0], s_out[1], opt_off):
                    changed = True

        # 3. Exceptional wing-pair signed-cycle paths (R_wb):
        for st_side in F_wb_start:
            if done_wb[st_side]:
                continue
            cur_s = st_side
            vis_s: set[int] = set()
            ready_wb = True
            while cur_s in wb_out:
                check(cur_s not in vis_s)
                vis_s.add(cur_s)
                sl = wb_out[cur_s]
                d = d_cyc[cur_s][sl // 2]
                if sl % 2 == 0:
                    cur_s = side_of_dart[U[d]]
                else:
                    tud = T_rec[U[d]]
                    if tud is None:
                        ready_wb = False
                        break
                    cur_s = side_of_dart[U[int(tud)]]
            if ready_wb:
                check(cur_s in wb_end_set and cur_s != st_side)
                done_wb[st_side] = True
                if need_wb_mate:
                    if install_from_dart_pair(side_darts[st_side][0], wb_mate_by_side[cur_s]):
                        changed = True
                else:
                    if install_from_sides_and_opt_offset(st_side, cur_s, None):
                        changed = True

        # 4. Actual-dart spliced-polygon `decode_gap` traces (R_poly):
        if use_poly == 1:
            for st_d in S_start:
                if done_poly[st_d]:
                    continue
                x = U[st_d]
                vis_p: set[int] = set()
                ready_p = True
                while x not in term_set:
                    if x not in splices and T_rec[x] is None:
                        ready_p = False
                        break
                    check(x not in vis_p)
                    vis_p.add(x)
                    if x in splices:
                        y = splices[x]
                    else:
                        y = int(T_rec[x])  # type: ignore[arg-type]
                    x = U[y]
                if ready_p:
                    done_poly[st_d] = True
                    term_side = side_of_dart[x]
                    check(term_side != side_of_dart[st_d] and term_side in mate_by_side)
                    if install_from_dart_pair(st_d, mate_by_side[term_side]):
                        changed = True

    check(all(fired_h4), "Unfired H_4 anchor at decoder termination")
    check(all(done_wb.values()), "Unfinished R_wb signed-cycle path at decoder termination")
    check(all(done_poly.values()), "Unfinished R_poly polygon trace at decoder termination")


# ---------------------------------------------------------------------------
# Suite 3: Proposition 1 minimum reduced cores (m <= 6, Fano m = 7, H_8 m = 8)
# ---------------------------------------------------------------------------


def min_seed_size(m: int, edges: list[tuple[int, ...]]) -> int:
    emasks = [sum(1 << v for v in e) for e in edges]
    full = (1 << m) - 1
    for k in range(1, m + 1):
        for comb_v in itertools.combinations(range(m), k):
            kn = sum(1 << v for v in comb_v)
            while True:
                add = 0
                for em in emasks:
                    unk = em & ~kn
                    if unk and (unk & (unk - 1)) == 0:
                        add |= unk
                if not add:
                    break
                kn |= add
            if kn == full:
                return k
    return m


def build_synthetic_two_sided_table_from_words(words: list[tuple[tuple[int, int], ...]], seed: int):
    """
    Build a fully relabelled two-sided (U, T) dart table from signed 3-variable circuit words
    plus open known-T path circuits, with random dart and side relabellings.
    """
    n_vars = 1 + max(v for w in words for v, _ in w)
    n_cols = len(words)
    n_open = max(1, n_cols - 1)
    total_darts = 6 * (n_cols + n_open)
    rng = random.Random(seed)
    labels = list(range(total_darts))
    rng.shuffle(labels)
    side_ids = list(range(2 * n_vars))
    rng.shuffle(side_ids)
    var_sides_raw = [(side_ids[2 * i], side_ids[2 * i + 1]) for i in range(n_vars)]

    U = list(range(total_darts))
    T = list(range(total_darts))
    side_darts_map: dict[int, list[int]] = {s: [] for s in range(2 * n_vars)}

    for c_i, word in enumerate(words):
        check(len(word) == 3)
        ds = labels[6 * c_i : 6 * c_i + 6]
        for pos, (v_id, sgn) in enumerate(word):
            a_d, b_d = ds[2 * pos], ds[2 * pos + 1]
            c_d = ds[(2 * pos + 2) % 6]
            T[a_d], T[b_d] = b_d, a_d
            U[b_d], U[c_d] = c_d, b_d
            s_plus, s_minus = var_sides_raw[v_id]
            d_plus, d_minus = (a_d, b_d) if sgn > 0 else (b_d, a_d)
            side_darts_map[s_plus].append(d_plus)
            side_darts_map[s_minus].insert(0, d_minus)

    for start in range(6 * n_cols, total_darts, 6):
        a_d, b_d, c_d, d_d, e_d, f_d = labels[start : start + 6]
        for x, y in ((a_d, b_d), (c_d, d_d), (e_d, f_d)):
            U[x], U[y] = y, x
        for x, y in ((b_d, c_d), (d_d, e_d)):
            T[x], T[y] = y, x

    # Apply consistent random cyclic rotation to each side's dart list so offsets are nontrivial:
    side_darts: list[list[int]] = []
    for s in range(2 * n_vars):
        ds_s = side_darts_map[s]
        if ds_s:
            rot = rng.randrange(len(ds_s))
            ds_s = ds_s[rot:] + ds_s[:rot]
        side_darts.append(ds_s)

    var_sides = sorted((min(a, b), max(a, b)) for a, b in var_sides_raw)
    u_edges = [(z, U[z]) for z in range(total_darts) if z < U[z]]
    closed_ut = [c for c in ut_components(U, T) if len(c) == 6 and all(T[d] != d for d in c)]
    cyc_set = {d for c in closed_ut for d in c}
    sigma_cyc = [1 if z in cyc_set else 0 for z, _ in u_edges]
    return U, T, sigma_cyc, side_darts, var_sides


def decode_standalone_two_sided(
    U: list[int],
    known_non_side_T: dict[int, int],
    sigma_cyc: list[int],
    side_darts: list[list[int]],
    code,
    need_wb_mate: bool = True,
) -> list[int]:
    """Unnamed standalone two-sided decoder receiving ONLY U, known non-side T, side_darts, and unnamed code."""
    e_adj, off_adj, F_seed, Pi_seed, off_seed, loc_rec, off_h68, off_h4, wb_rec, poly_rec = code
    F_H2, S_H2, F_H4, S_H4, alpha_loc, S_H68 = loc_rec
    n_darts = len(U)
    T_rec: list[int | None] = [known_non_side_T.get(d) for d in range(n_darts)]
    side_of_dart = {d: s_i for s_i, ds in enumerate(side_darts) for d in ds}
    pos_in_side = [{d: idx for idx, d in enumerate(ds)} for ds in side_darts]
    u_edges = [(z, U[z]) for z in range(n_darts) if z < U[z]]
    cyc_set = {d for idx_e, pr in enumerate(u_edges) if sigma_cyc[idx_e] for d in pr}
    d_cyc = [sorted(d for d in ds if d in cyc_set) for ds in side_darts]

    def install_band(dx: int, dy: int) -> bool:
        if dx not in side_of_dart or dy not in side_of_dart:
            return False
        if T_rec[dx] is not None:
            check(T_rec[dx] == dy and T_rec[dy] == dx)
            return False
        sa, sb = side_of_dart[dx], side_of_dart[dy]
        check(sa != sb)
        la, lb = side_darts[sa], side_darts[sb]
        k = len(la)
        check(k == len(lb))
        ia, ib = pos_in_side[sa][dx], pos_in_side[sb][dy]
        for t in range(k):
            x = la[(ia + t) % k]
            y = lb[(ib - t) % k]
            T_rec[x], T_rec[y] = y, x
        return True

    def install_sides_off(sa: int, sb: int, opt_off: int | None) -> bool:
        a, b = (sa, sb) if sa < sb else (sb, sa)
        if opt_off is None:
            check(not need_wb_mate)
            return install_band(side_darts[a][0], side_darts[b][-1])
        return install_band(side_darts[a][0], side_darts[b][int(opt_off)])

    for idx_e, off in zip(e_adj, off_adj):
        z, uz = u_edges[idx_e]
        install_sides_off(side_of_dart[z], side_of_dart[uz], off)

    s_h2_set = set(S_H2)
    cur_h2 = 0
    for u_s in F_H2:
        L = len(d_cyc[u_s])
        picks = [i for i in range(L) if (cur_h2 + i) in s_h2_set]
        check(len(picks) == 2)
        install_band(U[d_cyc[u_s][picks[0]]], U[d_cyc[u_s][picks[1]]])
        cur_h2 += L

    s_h68_set = set(S_H68)
    cur_h68 = 0
    it_h68 = iter(off_h68)
    for (ia, ib), off_s, a_flag in zip(Pi_seed, off_seed, alpha_loc):
        sa, sb = F_seed[ia], F_seed[ib]
        install_sides_off(sa, sb, off_s)
        if a_flag:
            comb_d = d_cyc[sa] + d_cyc[sb]
            L = len(comb_d)
            picks = [i for i in range(L) if (cur_h68 + i) in s_h68_set]
            check(len(picks) == 2)
            install_sides_off(side_of_dart[U[comb_d[picks[0]]]], side_of_dart[U[comb_d[picks[1]]]], next(it_h68))
            cur_h68 += L

    # Note: in a flat Kraft mixed-radix bitstream, dynamic H_4 offsets/rotations are emitted in the
    # deterministic ready-firing order of replay_unnamed_confluent_closure so each radix is known when read.
    s_h4_set = set(S_H4)
    cur_h4 = 0
    pending_h4: list[tuple[int, int, int, int | None]] = []
    for u_s, off_val in zip(F_H4, off_h4):
        L2 = 2 * len(d_cyc[u_s])
        picks = [i for i in range(L2) if (cur_h4 + i) in s_h4_set]
        check(len(picks) == 2)
        pending_h4.append((u_s, picks[0], picks[1], off_val))
        cur_h4 += L2

    replay_unnamed_confluent_closure(
        U,
        T_rec,
        u_edges,
        sigma_cyc,
        side_darts,
        side_of_dart,
        d_cyc,
        pending_h4,
        wb_rec,
        poly_rec,
        install_band,
        install_sides_off,
        need_wb_mate=need_wb_mate,
    )
    check(all(v is not None for v in T_rec), "Unassigned darts in standalone two-sided decoder")
    return [int(v) for v in T_rec]


def encode_standalone_two_sided(
    U: list[int],
    T: list[int],
    sigma_cyc: list[int],
    side_darts: list[list[int]],
    var_sides: list[tuple[int, int]],
    over_f2: bool,
    prefer_poly_on_tie: bool = False,
    need_wb_mate: bool = True,
    branch_hits: set[str] | None = None,
):
    e_adj, seeds_ord, loc_rec, wb_rec, poly_rec, h4_targs, h68_targs = reduce_two_sided_system_round5(
        U,
        T,
        sigma_cyc,
        side_darts,
        var_sides,
        over_f2,
        need_wb_mate=need_wb_mate,
        prefer_poly_on_tie=prefer_poly_on_tie,
        enforce_map_caps=False,
        branch_hits=branch_hits,
    )
    side_of_dart = {d: s_i for s_i, ds in enumerate(side_darts) for d in ds}
    u_edges = [(z, U[z]) for z in range(len(U)) if z < U[z]]

    def pair_offset(sa: int, sb: int) -> int:
        a, b = (sa, sb) if sa < sb else (sb, sa)
        return side_darts[b].index(T[side_darts[a][0]])

    off_adj = [pair_offset(side_of_dart[u_edges[i][0]], side_of_dart[u_edges[i][1]]) for i in e_adj]
    F_seed = sorted(u_s for p_i in seeds_ord for u_s in var_sides[p_i])
    pos_fs = {u_s: i for i, u_s in enumerate(F_seed)}
    Pi_seed = [(pos_fs[var_sides[p_i][0]], pos_fs[var_sides[p_i][1]]) for p_i in seeds_ord]
    off_seed = [pair_offset(*var_sides[p_i]) for p_i in seeds_ord]
    off_h68 = [pair_offset(*var_sides[h68_targs[p_i]]) for p_i in seeds_ord if p_i in h68_targs]
    off_h4 = [pair_offset(*var_sides[h4_targs[u_s]]) for u_s in loc_rec[2]]
    code = (e_adj, off_adj, F_seed, Pi_seed, off_seed, loc_rec, off_h68, off_h4, wb_rec, poly_rec)
    return code, len(seeds_ord)


def run_suite_3_proposition1_minimum_cores_and_barriers() -> None:
    # 1. Proposition 1(1): Lemma 1 pure 2-bootstrap floor(617 * m / 1260) (and floor(2468 * m / 5373))
    #    vs G1/G2 lower bounds for m = 1..6, PLUS exhaustive enumeration of all m-edge {2,3}-hypergraphs!
    expected_floors = {1: 0, 2: 0, 3: 1, 4: 1, 5: 2, 6: 2}
    min_req_g1_g2 = {1: 1, 2: 1, 3: 2, 4: 2, 5: 3, 6: 3}
    for m in range(1, 7):
        fl_lemma1 = (617 * m) // 1260
        fl_thm1 = (2468 * m) // 5373
        check(fl_lemma1 == expected_floors[m] and fl_thm1 == expected_floors[m] and fl_lemma1 < min_req_g1_g2[m])
        pool_m = list(itertools.combinations(range(m), 2)) + list(itertools.combinations(range(m), 3))
        surviving_m = 0
        for cand_m in itertools.combinations(pool_m, m):
            if all(sum(1 for e in cand_m if v in e) >= 2 for v in range(m)) and valid_core_sub(m, cand_m):
                surviving_m += 1
        check(surviving_m == 0, f"Unexpected valid {m}x{m} reduced {{2,3}}-core")

    # 2. Proposition 1(2): Exhaustive m = 7 classification across m_2 in {0, 1, 2, 3}:
    all_triples_7 = list(itertools.combinations(range(7), 3))
    fano = [(0, 1, 3), (1, 2, 4), (2, 3, 5), (3, 4, 6), (4, 5, 0), (5, 6, 1), (6, 0, 2)]

    def fano_isomorphic(edges7: list[tuple[int, ...]]) -> bool:
        if any(len(e) != 3 for e in edges7):
            return False
        target = {frozenset(e) for e in fano}
        for perm in itertools.permutations(range(7)):
            if {frozenset(perm[v] for v in e) for e in edges7} == target:
                return True
        return False

    for m2, w2_rep in [(0, []), (1, [(0, 1)]), (2, [(0, 1), (2, 3)]), (3, [(0, 1), (2, 3), (4, 5)])]:
        w2_sets = [frozenset(e) for e in w2_rep]
        valid_t = [t for t in all_triples_7 if not any(ws <= frozenset(t) for ws in w2_sets)]
        need_t = 7 - m2
        f2_cnt = 0
        q_cnt = 0

        def bt7(start_idx: int, chosen: list[tuple[int, int, int]]) -> None:
            nonlocal f2_cnt, q_cnt
            rem = need_t - len(chosen)
            cur_edges = list(w2_rep) + chosen
            if rem == 0:
                if any(sum(1 for e in cur_edges if v in e) < 2 for v in range(7)):
                    return
                if not valid_core_sub(7, cur_edges):
                    return
                # Unconditionally check Fano uniqueness BEFORE Hall / nonsingularity filtering:
                check(m2 == 0 and fano_isomorphic(cur_edges), "Non-Fano 7x7 core survived (C1)-(C3)")
                cols_d = [{v: 1 for v in e} for e in cur_edges]
                if len(rank_f2_cols(list(range(7)), cols_d)) == 7:
                    f2_cnt += 1
                emasks = [sum(1 << v for v in e) for e in cur_edges]
                if all(
                    functools.reduce(lambda a, b: a | b, (emasks[i] for i in range(7) if (sub >> i) & 1), 0).bit_count()
                    >= sub.bit_count()
                    for sub in range(1, 1 << 7)
                ):
                    q_cnt += 1
                return
            if len(valid_t) - start_idx < rem:
                return
            if sum(max(0, 2 - sum(1 for e in cur_edges if v in e)) for v in range(7)) > 3 * rem:
                return
            for idx in range(start_idx, len(valid_t) - rem + 1):
                t = valid_t[idx]
                ts = frozenset(t)
                ok = True
                for i in range(len(chosen)):
                    ci = frozenset(chosen[i])
                    inter = ts & ci
                    if len(inter) == 2 and ((ts | ci) - inter) in w2_sets:
                        ok = False
                        break
                    for j in range(i + 1, len(chosen)):
                        if len(ts | ci | frozenset(chosen[j])) <= 4:
                            ok = False
                            break
                    if not ok:
                        break
                if ok:
                    bt7(idx + 1, chosen + [t])

        if m2 == 0:
            bt7(1, [valid_t[0]])
        else:
            bt7(0, [])
        check(f2_cnt == 0, f"Unexpected F_2-nonsingular 7x7 core for m2={m2}")
        check(q_cnt == (6 if m2 == 0 else 0), f"Unexpected Q-nonsingular 7x7 count {q_cnt} for m2={m2}")

    # Direct Fano PG(2, 2) and H_8 properties & relabelled two-sided dart-table round trips:
    mat_fano = [[1 if r in fano[c] else 0 for c in range(7)] for r in range(7)]
    check(abs(int_det(mat_fano)) == 24)
    check(len(rank_f2_cols(list(range(7)), [{v: 1 for v in e} for e in fano])) == 4)
    check(min_seed_size(7, fano) == 3 and (2468 * 7) // 5373 == 3)

    h8 = [(0, 3, 4), (3, 5, 7), (0, 1, 6), (0, 2, 7), (2, 5, 6), (1, 4, 5), (1, 2, 3), (4, 6, 7)]
    check(valid_core_sub(8, h8))
    mat_h8 = [[1 if r in h8[c] else 0 for c in range(8)] for r in range(8)]
    check(int_det(mat_h8) == -27 and abs(int_det(mat_h8)) % 2 == 1)
    check(len(rank_f2_cols(list(range(8)), [{v: 1 for v in e} for e in h8])) == 8)
    check(min_seed_size(8, h8) == 3 and (2468 * 8) // 5373 == 3)

    # Multi-block k = 1, 2, 3 two-sided dart-table round trips for F_7^k (over Q) and H_8^k (over F_2 & Q):
    for k in (1, 2, 3):
        fano_k_words = [tuple((7 * b + v, 1) for v in e) for b in range(k) for e in fano]
        Uf, Tf, sig_f, sd_f, vs_f = build_synthetic_two_sided_table_from_words(fano_k_words, 700 + k)
        side_set_f = {d for ds in sd_f for d in ds}
        known_non_f = {d: Tf[d] for d in range(len(Uf)) if d not in side_set_f}
        for pref_poly in (False, True):
            code_f, sg_f = encode_standalone_two_sided(Uf, Tf, sig_f, sd_f, vs_f, over_f2=False, prefer_poly_on_tie=pref_poly)
            check(sg_f == 3 * k and sg_f <= (2468 * (7 * k)) // 5373)
            rec_Tf = decode_standalone_two_sided(Uf, known_non_f, sig_f, sd_f, code_f)
            check(rec_Tf == Tf)

        h8_k_words = [tuple((8 * b + v, 1) for v in e) for b in range(k) for e in h8]
        Uh, Th, sig_h, sd_h, vs_h = build_synthetic_two_sided_table_from_words(h8_k_words, 800 + k)
        side_set_h = {d for ds in sd_h for d in ds}
        known_non_h = {d: Th[d] for d in range(len(Uh)) if d not in side_set_h}
        for over_f2 in (True, False):
            for pref_poly in (False, True):
                code_h, sg_h = encode_standalone_two_sided(Uh, Th, sig_h, sd_h, vs_h, over_f2=over_f2, prefer_poly_on_tie=pref_poly)
                check(sg_h == 3 * k and sg_h <= (2468 * (8 * k)) // 5373)
                rec_Th = decode_standalone_two_sided(Uh, known_non_h, sig_h, sd_h, code_h)
                check(rec_Th == Th)


# ---------------------------------------------------------------------------
# Theorem 2 and Theorem 3 Unnamed Fixed-Map Encoders and Decoders
# ---------------------------------------------------------------------------


def build_super_faces_from_pre(
    F: list[int], n_darts: int, D_pre: list[int], Pi_pre: list[tuple[int, int]]
) -> tuple[list[list[int]], dict[int, int]]:
    d_pre_set = set(D_pre)
    T_pre = list(range(n_darts))
    for ia, ib in Pi_pre:
        x, y = D_pre[ia], D_pre[ib]
        T_pre[x], T_pre[y] = y, x
    F_hat = [F[T_pre[x]] for x in range(n_darts)]
    vis = [False] * n_darts
    sfaces: list[list[int]] = []
    for d in range(n_darts):
        if not vis[d]:
            cyc = []
            cur = d
            while not vis[cur]:
                vis[cur] = True
                cyc.append(cur)
                cur = F_hat[cur]
            rem_c = [x for x in cyc if x not in d_pre_set]
            check(len(rem_c) >= 1)
            m0 = min(rem_c)
            i0 = rem_c.index(m0)
            sfaces.append(rem_c[i0:] + rem_c[:i0])
    sfaces.sort(key=lambda c: c[0])
    sf_of = {d: u_idx for u_idx, sf in enumerate(sfaces) for d in sf}
    return sfaces, sf_of


def encode_thm2_superface(
    A: list[int],
    U: list[int],
    T: list[int],
    over_f2: bool,
    prefer_poly_on_tie: bool = False,
    branch_hits: set[str] | None = None,
):
    n_darts = len(A)
    n = n_darts // 12
    F, faces, face_of = compute_faces(A, U)
    f_cnt = len(faces)
    check(f_cnt == 2 * n + 2)

    r_adj: dict[int, list[tuple[int, int, int]]] = {i: [] for i in range(f_cnt)}
    for x in range(n_darts):
        y = T[x]
        if x < y and face_of[x] != face_of[y]:
            r_adj[face_of[x]].append((face_of[y], x, y))
            r_adj[face_of[y]].append((face_of[x], x, y))

    f_vis = [False] * f_cnt
    r_comps: list[list[int]] = []
    pre_bands: list[tuple[int, int]] = []
    for f0 in range(f_cnt):
        if not f_vis[f0]:
            comp_f = []
            tree_edges = []
            f_vis[f0] = True
            q = deque([f0])
            while q:
                u = q.popleft()
                comp_f.append(u)
                for w, dx, dy in r_adj[u]:
                    if not f_vis[w]:
                        f_vis[w] = True
                        tree_edges.append((u, w, dx, dy))
                        q.append(w)
            r_comps.append(comp_f)
            if len(comp_f) >= 3:
                t_deg = {u: 0 for u in comp_f}
                for u, w, _, _ in tree_edges:
                    t_deg[u] += 1
                    t_deg[w] += 1
                leaf = min(u for u in comp_f if t_deg[u] == 1)
                pre_bands.extend((dx, dy) for u, w, dx, dy in tree_edges if u != leaf and w != leaf)

    c_1 = sum(1 for c in r_comps if len(c) == 1)
    check(len(r_comps) == n + 1 and len(pre_bands) == c_1)

    D_pre = sorted(d for pr in pre_bands for d in pr)
    d_pre_set = set(D_pre)
    pos_dpre = {d: i for i, d in enumerate(D_pre)}
    Pi_pre = sorted((pos_dpre[x], pos_dpre[y]) for x, y in pre_bands)

    sfaces, sf_of = build_super_faces_from_pre(F, n_darts, D_pre, Pi_pre)
    f_hat = len(sfaces)
    tau_map: dict[int, int] = {}
    inter_in_sf: list[list[int]] = [[] for _ in range(f_hat)]
    for u_idx, sf in enumerate(sfaces):
        pos_sf = {d: i for i, d in enumerate(sf)}
        for i, d in enumerate(sf):
            td = T[d]
            if td == d:
                tau_map[d] = 0
            elif sf_of[td] == u_idx:
                tau_map[d] = 1 if i < pos_sf[td] else 2
            else:
                tau_map[d] = 3
                inter_in_sf[u_idx].append(d)

    rem_darts = sorted(set(range(n_darts)) - d_pre_set)
    tau_dart = [tau_map[d] for d in rem_darts]
    dipoles = sorted({(min(sf_of[d], sf_of[T[d]]), max(sf_of[d], sf_of[T[d]])) for d in rem_darts if tau_map[d] == 3})
    check(len(dipoles) == n + 1 - c_1)

    u_edges = [(z, U[z]) for z in range(n_darts) if z < U[z]]
    cyc_darts = {d for c in ut_components(U, T) if all(T[x] != x for x in c) for d in c}
    sigma_cyc = [1 if z in cyc_darts else 0 for z, _ in u_edges]

    e_adj, seeds_ord, loc_rec, wb_rec, poly_rec, h4_targs, h68_targs = reduce_two_sided_system_round5(
        U,
        T,
        sigma_cyc,
        inter_in_sf,
        dipoles,
        over_f2,
        need_wb_mate=True,
        prefer_poly_on_tie=prefer_poly_on_tie,
        enforce_map_caps=True,
        branch_hits=branch_hits,
    )

    def pair_offset(su: int, sw: int) -> int:
        a, b = (su, sw) if su < sw else (sw, su)
        return inter_in_sf[b].index(T[inter_in_sf[a][0]])

    off_adj = [pair_offset(sf_of[u_edges[i][0]], sf_of[u_edges[i][1]]) for i in e_adj]
    F_seed = sorted(u_s for p_i in seeds_ord for u_s in dipoles[p_i])
    pos_fs = {u_s: i for i, u_s in enumerate(F_seed)}
    Pi_dip = [(pos_fs[dipoles[p_i][0]], pos_fs[dipoles[p_i][1]]) for p_i in seeds_ord]
    off_seed = [pair_offset(*dipoles[p_i]) for p_i in seeds_ord]
    off_h68 = [pair_offset(*dipoles[h68_targs[p_i]]) for p_i in seeds_ord if p_i in h68_targs]
    off_h4 = [pair_offset(*dipoles[h4_targs[u_s]]) for u_s in loc_rec[2]]

    # Verify Kraft leaf offset product <= 2^(5n + 1):
    dip_of_sf = {u_s: p_i for p_i, pr in enumerate(dipoles) for u_s in pr}
    used_dips = [dip_of_sf[sf_of[u_edges[i][0]]] for i in e_adj]
    used_dips.extend(seeds_ord)
    used_dips.extend(h68_targs[p_i] for p_i in seeds_ord if p_i in h68_targs)
    used_dips.extend(h4_targs[u_s] for u_s in loc_rec[2])
    check(len(used_dips) == len(set(used_dips)))
    prod_off = 1
    for p_i in used_dips:
        prod_off *= len(inter_in_sf[dipoles[p_i][0]])
    check(prod_off <= 2 ** (5 * n + 1))

    s_glob = len(seeds_ord)
    check(c_1 + s_glob <= (2468 * (n + 1) + 2905 * c_1) // 5373)
    code = (D_pre, Pi_pre, tau_dart, sigma_cyc, e_adj, off_adj, F_seed, Pi_dip, off_seed, loc_rec, off_h68, off_h4, wb_rec, poly_rec)
    return code, c_1, s_glob


def decode_thm2_superface(A: list[int], U: list[int], code) -> list[int]:
    (D_pre, Pi_pre, tau_dart, sigma_cyc, e_adj, off_adj, F_seed, Pi_dip, off_seed, loc_rec, off_h68, off_h4, wb_rec, poly_rec) = code
    F_H2, S_H2, F_H4, S_H4, alpha_loc, S_H68 = loc_rec
    n_darts = len(A)
    F, _, _ = compute_faces(A, U)
    T_rec: list[int | None] = [None] * n_darts
    for ia, ib in Pi_pre:
        x, y = D_pre[ia], D_pre[ib]
        T_rec[x], T_rec[y] = y, x

    sfaces, sf_of = build_super_faces_from_pre(F, n_darts, D_pre, Pi_pre)
    f_hat = len(sfaces)
    rem_darts = sorted(set(range(n_darts)) - set(D_pre))
    tau_map = dict(zip(rem_darts, tau_dart))
    inter_in_sf: list[list[int]] = [[] for _ in range(f_hat)]
    pos_in_inter: list[dict[int, int]] = [{} for _ in range(f_hat)]
    for u_idx, sf in enumerate(sfaces):
        st: list[int] = []
        for d in sf:
            tv = tau_map[d]
            if tv == 0:
                T_rec[d] = d
            elif tv == 1:
                st.append(d)
            elif tv == 2:
                od = st.pop()
                T_rec[od], T_rec[d] = d, od
            else:
                pos_in_inter[u_idx][d] = len(inter_in_sf[u_idx])
                inter_in_sf[u_idx].append(d)
        check(not st)

    side_of_dart = {d: u_idx for u_idx, ds in enumerate(inter_in_sf) for d in ds}
    u_edges = [(z, U[z]) for z in range(n_darts) if z < U[z]]
    cyc_set = {d for idx_e, pr in enumerate(u_edges) if sigma_cyc[idx_e] for d in pr}
    d_cyc = [sorted(d for d in inter_in_sf[u_idx] if d in cyc_set) for u_idx in range(f_hat)]

    def install_band(x: int, y: int) -> bool:
        if x not in side_of_dart or y not in side_of_dart:
            return False
        if T_rec[x] is not None:
            check(T_rec[x] == y and T_rec[y] == x)
            return False
        su, sw = sf_of[x], sf_of[y]
        check(su != sw)
        lu, lw = inter_in_sf[su], inter_in_sf[sw]
        k = len(lu)
        check(k == len(lw))
        iu, iw = pos_in_inter[su][x], pos_in_inter[sw][y]
        for t in range(k):
            dx, dy = lu[(iu + t) % k], lw[(iw - t) % k]
            T_rec[dx], T_rec[dy] = dy, dx
        return True

    def install_pair_off(su: int, sw: int, opt_off: int | None) -> bool:
        a, b = (su, sw) if su < sw else (sw, su)
        check(opt_off is not None)
        return install_band(inter_in_sf[a][0], inter_in_sf[b][int(opt_off)])

    for idx_e, off in zip(e_adj, off_adj):
        z, uz = u_edges[idx_e]
        install_pair_off(sf_of[z], sf_of[uz], off)

    s_h2_set = set(S_H2)
    cur_h2 = 0
    for u_s in F_H2:
        L = len(d_cyc[u_s])
        picks = [i for i in range(L) if (cur_h2 + i) in s_h2_set]
        check(len(picks) == 2)
        install_band(U[d_cyc[u_s][picks[0]]], U[d_cyc[u_s][picks[1]]])
        cur_h2 += L

    s_h68_set = set(S_H68)
    cur_h68 = 0
    it_h68 = iter(off_h68)
    for (ia, ib), off_s, a_flag in zip(Pi_dip, off_seed, alpha_loc):
        su, sw = F_seed[ia], F_seed[ib]
        install_pair_off(su, sw, off_s)
        if a_flag:
            comb_d = d_cyc[su] + d_cyc[sw]
            L = len(comb_d)
            picks = [i for i in range(L) if (cur_h68 + i) in s_h68_set]
            check(len(picks) == 2)
            install_pair_off(side_of_dart[U[comb_d[picks[0]]]], side_of_dart[U[comb_d[picks[1]]]], next(it_h68))
            cur_h68 += L

    s_h4_set = set(S_H4)
    cur_h4 = 0
    pending_h4: list[tuple[int, int, int, int | None]] = []
    for u_s, off_val in zip(F_H4, off_h4):
        L2 = 2 * len(d_cyc[u_s])
        picks = [i for i in range(L2) if (cur_h4 + i) in s_h4_set]
        check(len(picks) == 2)
        pending_h4.append((u_s, picks[0], picks[1], off_val))
        cur_h4 += L2

    replay_unnamed_confluent_closure(
        U,
        T_rec,
        u_edges,
        sigma_cyc,
        inter_in_sf,
        side_of_dart,
        d_cyc,
        pending_h4,
        wb_rec,
        poly_rec,
        install_band,
        install_pair_off,
        need_wb_mate=True,
    )
    check(all(v is not None for v in T_rec))
    return [int(v) for v in T_rec]


def reconstruct_bundle_intervals_from_masks(
    faces: list[list[int]], tau_dart: list[int], beta_start: list[int]
) -> tuple[list[list[int]], list[list[list[int]]]]:
    f_cnt = len(faces)
    per_face_slots: list[list[list[int]]] = [[] for _ in range(f_cnt)]
    all_intervals: list[list[int]] = []
    for u_idx, fc in enumerate(faces):
        lu = [d for d in fc if tau_dart[d] == 3]
        if not lu:
            continue
        starts = [i for i, d in enumerate(lu) if beta_start[d] == 1]
        check(len(starts) >= 1)
        k = len(lu)
        m_u = len(starts)
        for r in range(m_u):
            s0 = starts[r]
            if m_u == 1:
                sl = lu[s0:] + lu[:s0]
            else:
                s1 = starts[(r + 1) % m_u]
                ln = (s1 - s0) % k
                sl = [lu[(s0 + t) % k] for t in range(ln)]
            per_face_slots[u_idx].append(sl)
            all_intervals.append(sl)
    all_intervals.sort(key=lambda iv: iv[0])
    return all_intervals, per_face_slots


def extract_bundles_and_beta_start(
    faces: list[list[int]], face_of: list[int], T: list[int]
) -> tuple[list[int], list[int], list[list[int]], list[tuple[int, int]]]:
    n_darts = len(T)
    f_cnt = len(faces)
    tau_dart = [0] * n_darts
    inter_L: list[list[int]] = [[] for _ in range(f_cnt)]
    for u_idx, fc in enumerate(faces):
        pos_fc = {d: i for i, d in enumerate(fc)}
        for i, d in enumerate(fc):
            td = T[d]
            if td == d:
                tau_dart[d] = 0
            elif face_of[td] == u_idx:
                tau_dart[d] = 1 if i < pos_fc[td] else 2
            else:
                tau_dart[d] = 3
                inter_L[u_idx].append(d)

    prev_in_L = [{lu[i]: lu[(i - 1) % len(lu)] for i in range(len(lu))} for lu in inter_L]
    beta_start = [0] * n_darts
    done_2face: set[int] = set()
    for u_idx, lu in enumerate(inter_L):
        if not lu or u_idx in done_2face:
            continue
        k = len(lu)
        all_cont = all(
            face_of[T[lu[(i - 1) % k]]] == face_of[T[lu[i]]]
            and prev_in_L[face_of[T[lu[i]]]][T[lu[(i - 1) % k]]] == T[lu[i]]
            for i in range(k)
        )
        if all_cont:
            w_idx = face_of[T[lu[0]]]
            a_f, b_f = (u_idx, w_idx) if u_idx < w_idx else (w_idx, u_idx)
            la = inter_L[a_f]
            beta_start[la[0]] = 1
            beta_start[T[la[-1]]] = 1
            done_2face.add(a_f)
            done_2face.add(b_f)
        else:
            for i, d in enumerate(lu):
                dp = lu[(i - 1) % k]
                w_idx = face_of[T[d]]
                if not (face_of[T[dp]] == w_idx and prev_in_L[w_idx][T[dp]] == T[d]):
                    beta_start[d] = 1

    intervals, _ = reconstruct_bundle_intervals_from_masks(faces, tau_dart, beta_start)
    idx_of_start = {iv[0]: idx for idx, iv in enumerate(intervals)}
    bundles: list[tuple[int, int]] = []
    for idx_a, iv_a in enumerate(intervals):
        idx_b = idx_of_start[T[iv_a[-1]]]
        if idx_a < idx_b:
            bundles.append((idx_a, idx_b))
    return tau_dart, beta_start, intervals, bundles


def encode_thm2_bundles(
    A: list[int],
    U: list[int],
    T: list[int],
    over_f2: bool,
    tree_mode: bool = False,
    prefer_poly_on_tie: bool = False,
):
    n_darts = len(A)
    n = n_darts // 12
    _, faces, face_of = compute_faces(A, U)
    tau_dart, beta_start, intervals, bundles = extract_bundles_and_beta_start(faces, face_of, T)
    e_tilde = len(bundles)
    b_1 = e_tilde - (n + 1)
    check(0 <= b_1 <= 2 * n and (not tree_mode or b_1 == 0))

    u_edges = [(z, U[z]) for z in range(n_darts) if z < U[z]]
    closed_ut = sorted((sorted(c) for c in ut_components(U, T) if all(T[d] != d for d in c)), key=lambda c: c[0])
    cyc_darts = {d for c in closed_ut for d in c}
    sigma_cyc = [1 if z in cyc_darts else 0 for z, _ in u_edges]

    iv_of_dart = {d: i for i, iv in enumerate(intervals) for d in iv}
    bun_of_iv = {ia: r for r, (ia, ib) in enumerate(bundles)} | {ib: r for r, (ia, ib) in enumerate(bundles)}
    C = [U[T[d]] for d in range(n_darts)]
    atilde_rows: list[dict[int, int]] = [{} for _ in range(e_tilde)]
    for col_i, comp in enumerate(closed_ut):
        x0 = comp[0]
        for d_plus in (x0, C[x0], C[C[x0]]):
            if tau_dart[d_plus] == 3:
                ia = iv_of_dart[d_plus]
                r_b = bun_of_iv[ia]
                sgn = 1 if ia == bundles[r_b][0] else -1
                atilde_rows[r_b][col_i] = atilde_rows[r_b].get(col_i, 0) + sgn
    col_ids = list(range(n + 1))
    basis_rows = set(rank_f2_cols(col_ids, atilde_rows) if over_f2 else rank_q_cols(col_ids, atilde_rows))
    check(len(basis_rows) == n + 1)

    pre_bundles = [bundles[r] for r in range(e_tilde) if r not in basis_rows]
    S_pre = sorted(iv_i for pr in pre_bundles for iv_i in pr)
    pos_spre = {iv_i: i for i, iv_i in enumerate(S_pre)}
    Pi_pre = sorted((pos_spre[ia], pos_spre[ib]) for ia, ib in pre_bundles)

    s_pre_set = set(S_pre)
    rem_iv_ids = [i for i in range(2 * e_tilde) if i not in s_pre_set]
    new_iv_pos = {old_i: new_i for new_i, old_i in enumerate(rem_iv_ids)}
    rem_side_darts = [intervals[old_i] for old_i in rem_iv_ids]
    basis_vars = sorted((new_iv_pos[bundles[r][0]], new_iv_pos[bundles[r][1]]) for r in sorted(basis_rows))

    e_adj, seeds_ord, loc_rec, wb_rec, poly_rec, _, _ = reduce_two_sided_system_round5(
        U,
        T,
        sigma_cyc,
        rem_side_darts,
        basis_vars,
        over_f2,
        need_wb_mate=False,
        prefer_poly_on_tie=prefer_poly_on_tie,
        enforce_map_caps=True,
    )
    check(not wb_rec[3], "Offset-free bundle mode must omit S_wb_mate")
    F_seed = sorted(u_s for p_i in seeds_ord for u_s in basis_vars[p_i])
    pos_fs = {u_s: i for i, u_s in enumerate(F_seed)}
    Pi_seed = [(pos_fs[basis_vars[p_i][0]], pos_fs[basis_vars[p_i][1]]) for p_i in seeds_ord]
    s_glob = len(seeds_ord)
    check(s_glob <= (2468 * (n + 1)) // 5373)

    if tree_mode:
        code = (tau_dart, beta_start, sigma_cyc, e_adj, F_seed, Pi_seed, loc_rec, wb_rec, poly_rec)
    else:
        code = (tau_dart, beta_start, sigma_cyc, S_pre, Pi_pre, e_adj, F_seed, Pi_seed, loc_rec, wb_rec, poly_rec)
    return code, b_1, s_glob


def decode_thm2_bundles(A: list[int], U: list[int], code, tree_mode: bool = False) -> list[int]:
    if tree_mode:
        tau_dart, beta_start, sigma_cyc, e_adj, F_seed, Pi_seed, loc_rec, wb_rec, poly_rec = code
        S_pre, Pi_pre = [], []
    else:
        tau_dart, beta_start, sigma_cyc, S_pre, Pi_pre, e_adj, F_seed, Pi_seed, loc_rec, wb_rec, poly_rec = code
    F_H2, S_H2, F_H4, S_H4, alpha_loc, S_H68 = loc_rec
    n_darts = len(A)
    _, faces, _ = compute_faces(A, U)
    T_rec: list[int | None] = [None] * n_darts
    for fc in faces:
        st: list[int] = []
        for d in fc:
            tv = tau_dart[d]
            if tv == 0:
                T_rec[d] = d
            elif tv == 1:
                st.append(d)
            elif tv == 2:
                od = st.pop()
                T_rec[od], T_rec[d] = d, od
        check(not st)

    intervals, _ = reconstruct_bundle_intervals_from_masks(faces, tau_dart, beta_start)
    iv_of_dart = {d: i for i, iv in enumerate(intervals) for d in iv}

    def install_global_intervals(ia: int, ib: int) -> bool:
        iva, ivb = intervals[ia], intervals[ib]
        if T_rec[iva[0]] is not None:
            check(T_rec[iva[0]] == ivb[-1])
            return False
        k = len(iva)
        check(k == len(ivb) and ia != ib)
        for t in range(k):
            T_rec[iva[t]], T_rec[ivb[k - 1 - t]] = ivb[k - 1 - t], iva[t]
        return True

    for pa, pb in Pi_pre:
        install_global_intervals(S_pre[pa], S_pre[pb])

    s_pre_set = set(S_pre)
    rem_iv_ids = [i for i in range(len(intervals)) if i not in s_pre_set]
    rem_side_darts = [intervals[old_i] for old_i in rem_iv_ids]
    side_of_dart = {d: s_i for s_i, ds in enumerate(rem_side_darts) for d in ds}
    u_edges = [(z, U[z]) for z in range(n_darts) if z < U[z]]
    cyc_set = {d for idx_e, pr in enumerate(u_edges) if sigma_cyc[idx_e] for d in pr}
    d_cyc = [sorted(d for d in ds if d in cyc_set) for ds in rem_side_darts]

    def install_rem_sides(sa: int, sb: int, _opt_off: int | None = None) -> bool:
        return install_global_intervals(rem_iv_ids[sa], rem_iv_ids[sb])

    def install_from_dart_pair(dx: int, dy: int) -> bool:
        if tau_dart[dx] == 3 and tau_dart[dy] == 3:
            return install_global_intervals(iv_of_dart[dx], iv_of_dart[dy])
        return False

    for idx_e in e_adj:
        z, uz = u_edges[idx_e]
        install_rem_sides(side_of_dart[z], side_of_dart[uz])

    s_h2_set = set(S_H2)
    cur_h2 = 0
    for u_s in F_H2:
        L = len(d_cyc[u_s])
        picks = [i for i in range(L) if (cur_h2 + i) in s_h2_set]
        check(len(picks) == 2)
        install_rem_sides(side_of_dart[U[d_cyc[u_s][picks[0]]]], side_of_dart[U[d_cyc[u_s][picks[1]]]])
        cur_h2 += L

    s_h68_set = set(S_H68)
    cur_h68 = 0
    for (ia, ib), a_flag in zip(Pi_seed, alpha_loc):
        sa, sb = F_seed[ia], F_seed[ib]
        install_rem_sides(sa, sb)
        if a_flag:
            comb_d = d_cyc[sa] + d_cyc[sb]
            L = len(comb_d)
            picks = [i for i in range(L) if (cur_h68 + i) in s_h68_set]
            check(len(picks) == 2)
            install_rem_sides(side_of_dart[U[comb_d[picks[0]]]], side_of_dart[U[comb_d[picks[1]]]])
            cur_h68 += L

    s_h4_set = set(S_H4)
    cur_h4 = 0
    pending_h4: list[tuple[int, int, int, int | None]] = []
    for u_s in F_H4:
        L2 = 2 * len(d_cyc[u_s])
        picks = [i for i in range(L2) if (cur_h4 + i) in s_h4_set]
        check(len(picks) == 2)
        pending_h4.append((u_s, picks[0], picks[1], None))
        cur_h4 += L2

    replay_unnamed_confluent_closure(
        U,
        T_rec,
        u_edges,
        sigma_cyc,
        rem_side_darts,
        side_of_dart,
        d_cyc,
        pending_h4,
        wb_rec,
        poly_rec,
        install_from_dart_pair,
        install_rem_sides,
        need_wb_mate=False,
    )
    check(all(v is not None for v in T_rec))
    return [int(v) for v in T_rec]


def greedy_caro_wei_independent_set(verts: list[int], adj: dict[int, set[int]]) -> set[int]:
    v0 = len(verts)
    e0 = sum(len(adj[u]) for u in verts) // 2
    alive = set(verts)
    indep: set[int] = set()
    while alive:
        u_star = min(alive, key=lambda u: (sum(1 for w in adj[u] if w in alive), u))
        indep.add(u_star)
        alive -= {u_star} | (adj[u_star] & alive)
    cw_sum = sum(Fraction(1, len(adj[u]) + 1) for u in verts)
    check(Fraction(len(indep), 1) >= cw_sum >= Fraction(v0 * v0, v0 + 2 * e0) and len(indep) < v0)
    return indep


def kempe_5color_planar(verts: list[int], cyc_adj: dict[int, list[int]]) -> tuple[dict[int, int], int]:
    adj_sets = {u: set(cyc_adj[u]) for u in verts}
    alive = set(verts)
    elim_order: list[tuple[int, list[int]]] = []
    while alive:
        u = min(alive, key=lambda x: (len(adj_sets[x] & alive), x))
        cyc_u = [w for w in cyc_adj[u] if w in alive]
        check(len(cyc_u) <= 5)
        elim_order.append((u, cyc_u))
        alive.remove(u)

    color: dict[int, int] = {}
    placed: set[int] = set()
    swaps = 0
    for u, cyc_u in reversed(elim_order):
        used = {color[w] for w in cyc_u}
        if len(used) < 5:
            color[u] = min(c for c in range(5) if c not in used)
        else:
            swaps += 1
            w0, w1, w2, w3, _ = cyc_u
            c0, c1, c2, c3, _ = (color[w] for w in cyc_u)
            comp02 = {w0}
            q = deque([w0])
            while q:
                cur = q.popleft()
                for nb in adj_sets[cur]:
                    if nb in placed and nb not in comp02 and color[nb] in (c0, c2):
                        comp02.add(nb)
                        q.append(nb)
            if w2 not in comp02:
                for x in comp02:
                    color[x] = c2 if color[x] == c0 else c0
                color[u] = c0
            else:
                comp13 = {w1}
                q = deque([w1])
                while q:
                    cur = q.popleft()
                    for nb in adj_sets[cur]:
                        if nb in placed and nb not in comp13 and color[nb] in (c1, c3):
                            comp13.add(nb)
                            q.append(nb)
                check(w3 not in comp13)
                for x in comp13:
                    color[x] = c3 if color[x] == c1 else c1
                color[u] = c1
        placed.add(u)
    for u in verts:
        for w in adj_sets[u]:
            check(color[u] != color[w], "Improper Kempe 5-coloring")
    return color, swaps


def exact_4color_planar(verts: list[int], adj: dict[int, set[int]]) -> dict[int, int]:
    order_v = sorted(verts, key=lambda u: (-len(adj[u]), u))
    color: dict[int, int] = {}

    def bt() -> bool:
        if len(color) == len(order_v):
            return True
        uncolored = [u for u in order_v if u not in color]
        u = max(uncolored, key=lambda x: (len({color[w] for w in adj[x] if w in color}), len(adj[x]), -x))
        used = {color[w] for w in adj[u] if w in color}
        for c in range(4):
            if c not in used:
                color[u] = c
                if bt():
                    return True
                del color[u]
        return False

    check(bt())
    return color


def decode_ribbon_component_word(word: str) -> tuple[list[int], list[int], list[list[int]]]:
    m2 = len(word)
    T_tree = list(range(m2))
    T_rem = list(range(m2))
    st_tree: list[int] = []
    st_chord: list[int] = []
    for t, ch in enumerate(word):
        if ch == "[":
            st_tree.append(t)
        elif ch == "]":
            ot = st_tree.pop()
            T_tree[ot], T_tree[t] = t, ot
        elif ch == "(":
            st_chord.append(t)
        elif ch == ")":
            oc = st_chord.pop()
            T_rem[oc], T_rem[t] = t, oc
        else:
            raise RuntimeError(f"Unexpected contour symbol {ch}")
    check(not st_tree and not st_chord)
    F0 = [(T_tree[t] + 1) % m2 for t in range(m2)]
    T0 = [T_tree[T_rem[t]] for t in range(m2)]

    vis = [False] * m2
    root_cyc: list[int] = []
    cur = 0
    while not vis[cur]:
        vis[cur] = True
        root_cyc.append(cur)
        cur = F0[cur]
    non_root: list[list[int]] = []
    for t0 in range(m2):
        if not vis[t0]:
            cyc = []
            cur = t0
            while not vis[cur]:
                vis[cur] = True
                cyc.append(cur)
                cur = F0[cur]
            m0 = min(cyc)
            i0 = cyc.index(m0)
            non_root.append(cyc[i0:] + cyc[:i0])
    non_root.sort(key=lambda c: c[0])
    return F0, T0, [root_cyc] + non_root


def encode_ribbon_component_word(
    comp_faces: list[int],
    root_face: int,
    per_face_slots: list[list[list[int]]],
    partner_of_slot: dict[tuple[int, int], tuple[int, int]],
) -> tuple[str, list[list[int]]]:
    half_edges = [(f, s) for f in comp_faces for s in range(len(per_face_slots[f]))]
    he_idx = {hs: i for i, hs in enumerate(half_edges)}
    m2 = len(half_edges)
    F0 = [0] * m2
    T0 = [0] * m2
    for f in comp_faces:
        m_f = len(per_face_slots[f])
        for s in range(m_f):
            i_cur = he_idx[(f, s)]
            F0[i_cur] = he_idx[(f, (s + 1) % m_f)]
            T0[i_cur] = he_idx[partner_of_slot[(f, s)]]
    vis_f = {root_face}
    tree_he: set[int] = set()
    q = deque([root_face])
    while q:
        u = q.popleft()
        for s in range(len(per_face_slots[u])):
            w, sw = partner_of_slot[(u, s)]
            if w not in vis_f:
                vis_f.add(w)
                tree_he.add(he_idx[(u, s)])
                tree_he.add(he_idx[(w, sw)])
                q.append(w)
    T_tree = [T0[i] if i in tree_he else i for i in range(m2)]
    F_hat = [F0[T_tree[i]] for i in range(m2)]
    cur = he_idx[(root_face, 0)]
    contour: list[int] = []
    for _ in range(m2):
        contour.append(cur)
        cur = F_hat[cur]
    pos_c = {h: t for t, h in enumerate(contour)}
    chars = []
    for t, h in enumerate(contour):
        t_mate = pos_c[T0[h]]
        if h in tree_he:
            chars.append("[" if t < t_mate else "]")
        else:
            chars.append("(" if t < t_mate else ")")
    word = "".join(chars)
    _, _, abs_cycles = decode_ribbon_component_word(word)
    return word, abs_cycles


def install_cover_and_extract_Jw(
    faces: list[list[int]],
    tau_dart: list[int],
    beta_start: list[int],
    F_roots: list[int],
    W_concat: str,
    delta_end: list[int],
    gamma_cov: list[int],
    F_cov: list[int],
    sigma_cov: list[int],
    rho_cov: list[int],
) -> tuple[list[int | None], list[list[list[int]]]]:
    n_darts = len(tau_dart)
    T_rec: list[int | None] = [None] * n_darts
    for fc in faces:
        st: list[int] = []
        for d in fc:
            tv = tau_dart[d]
            if tv == 0:
                T_rec[d] = d
            elif tv == 1:
                st.append(d)
            elif tv == 2:
                od = st.pop()
                T_rec[od], T_rec[d] = d, od
        check(not st)

    _, per_face_slots = reconstruct_bundle_intervals_from_masks(faces, tau_dart, beta_start)
    words: list[str] = []
    start_p = 0
    for i, bit in enumerate(delta_end):
        if bit == 1:
            words.append(W_concat[start_p : i + 1])
            start_p = i + 1
    check(start_p == len(W_concat) and len(words) == len(F_roots))

    g_ptr = 0
    cov_ptr = 0
    J_by_w: list[list[list[int]]] = []
    for r_star, w_str in zip(F_roots, words):
        _, T0, abs_cycles = decode_ribbon_component_word(w_str)
        cov_info: dict[int, tuple[int, int]] = {0: (r_star, 0)}
        indep_local_to_global: dict[int, int] = {}
        for cyc_idx in range(1, len(abs_cycles)):
            is_c = gamma_cov[g_ptr]
            g_ptr += 1
            if is_c == 1:
                cov_info[cyc_idx] = (F_cov[sigma_cov[cov_ptr]], rho_cov[cov_ptr])
                cov_ptr += 1
            else:
                indep_local_to_global[cyc_idx] = len(J_by_w)
                J_by_w.append([[] for _ in range(len(abs_cycles[cyc_idx]))])
        cyc_and_slot = {h_id: (c_i, s_p) for c_i, cyc in enumerate(abs_cycles) for s_p, h_id in enumerate(cyc)}
        for h_a in range(len(w_str)):
            h_b = T0[h_a]
            if h_a < h_b:
                ca, sa = cyc_and_slot[h_a]
                cb, sb = cyc_and_slot[h_b]
                if ca in cov_info and cb in cov_info:
                    fa, ra = cov_info[ca]
                    fb, rb = cov_info[cb]
                    iva = per_face_slots[fa][(ra + sa) % len(per_face_slots[fa])]
                    ivb = per_face_slots[fb][(rb + sb) % len(per_face_slots[fb])]
                    k = len(iva)
                    for t in range(k):
                        T_rec[iva[t]], T_rec[ivb[k - 1 - t]] = ivb[k - 1 - t], iva[t]
                elif ca in cov_info and cb in indep_local_to_global:
                    fa, ra = cov_info[ca]
                    J_by_w[indep_local_to_global[cb]][sb] = per_face_slots[fa][(ra + sa) % len(per_face_slots[fa])]
                elif cb in cov_info and ca in indep_local_to_global:
                    fb, rb = cov_info[cb]
                    J_by_w[indep_local_to_global[ca]][sa] = per_face_slots[fb][(rb + sb) % len(per_face_slots[fb])]
                else:
                    raise RuntimeError("Internal edge inside independent set I")
    return T_rec, J_by_w


def encode_thm3_unconditional(
    A: list[int],
    U: list[int],
    T: list[int],
    over_f2: bool,
    use_four_color: bool = True,
    prefer_poly_on_tie: bool = False,
):
    n_darts = len(A)
    n = n_darts // 12
    _, faces, face_of = compute_faces(A, U)
    f_cnt = len(faces)
    tau_dart, beta_start, intervals, bundles = extract_bundles_and_beta_start(faces, face_of, T)
    _, per_face_slots = reconstruct_bundle_intervals_from_masks(faces, tau_dart, beta_start)

    u_edges = [(z, U[z]) for z in range(n_darts) if z < U[z]]
    cyc_darts = {d for c in ut_components(U, T) if all(T[x] != x for x in c) for d in c}
    sigma_cyc = [1 if z in cyc_darts else 0 for z, _ in u_edges]

    slot_of_start = {sl[0]: (u_f, s_i) for u_f in range(f_cnt) for s_i, sl in enumerate(per_face_slots[u_f])}
    partner_of_slot: dict[tuple[int, int], tuple[int, int]] = {}
    for ia, ib in bundles:
        u1, s1 = slot_of_start[intervals[ia][0]]
        u2, s2 = slot_of_start[intervals[ib][0]]
        partner_of_slot[(u1, s1)] = (u2, s2)
        partner_of_slot[(u2, s2)] = (u1, s1)

    vis_f = [False] * f_cnt
    comp_records = []
    for f0 in range(f_cnt):
        if not vis_f[f0] and per_face_slots[f0]:
            comp_f = []
            vis_f[f0] = True
            q = deque([f0])
            while q:
                u = q.popleft()
                comp_f.append(u)
                for s_i in range(len(per_face_slots[u])):
                    w, _ = partner_of_slot[(u, s_i)]
                    if not vis_f[w]:
                        vis_f[w] = True
                        q.append(w)
            comp_f.sort()
            cyc_adj: dict[int, list[int]] = {}
            adj_sets: dict[int, set[int]] = {}
            for u in comp_f:
                seen_nb: set[int] = set()
                c_list = []
                for s_i in range(len(per_face_slots[u])):
                    w, _ = partner_of_slot[(u, s_i)]
                    if w not in seen_nb:
                        seen_nb.add(w)
                        c_list.append(w)
                cyc_adj[u] = c_list
                adj_sets[u] = seen_nb
            i_cw = greedy_caro_wei_independent_set(comp_f, adj_sets)
            col_map = exact_4color_planar(comp_f, adj_sets) if use_four_color else kempe_5color_planar(comp_f, cyc_adj)[0]
            n_col = 4 if use_four_color else 5
            best_cls = max(([u for u in comp_f if col_map[u] == c] for c in range(n_col)), key=lambda cls: (len(cls), cls))
            indep_real = i_cw if len(i_cw) > len(best_cls) else set(best_cls)
            cov_real = set(comp_f) - indep_real
            comp_records.append((min(cov_real), comp_f, indep_real))

    comp_records.sort(key=lambda rec: rec[0])
    F_roots = [rec[0] for rec in comp_records]
    words: list[str] = []
    delta_end: list[int] = []
    gamma_cov: list[int] = []
    cov_faces_ordered: list[int] = []
    rho_cov_raw: list[int] = []
    indep_faces_ordered: list[int] = []
    rho_indep_by_idx: list[int] = []

    for r_star, comp_f, indep_real in comp_records:
        w_str, abs_cycles = encode_ribbon_component_word(comp_f, r_star, per_face_slots, partner_of_slot)
        words.append(w_str)
        delta_end.extend([0] * (len(w_str) - 1) + [1])
        F0, T0, _ = decode_ribbon_component_word(w_str)
        he_actual: list[tuple[int, int] | None] = [None] * len(w_str)
        he_actual[0] = (r_star, 0)
        st_he = [0]
        while st_he:
            t_cur = st_he.pop()
            f_cur, s_cur = he_actual[t_cur]  # type: ignore[misc]
            m_f = len(per_face_slots[f_cur])
            if he_actual[F0[t_cur]] is None:
                he_actual[F0[t_cur]] = (f_cur, (s_cur + 1) % m_f)
                st_he.append(F0[t_cur])
            if he_actual[T0[t_cur]] is None:
                he_actual[T0[t_cur]] = partner_of_slot[(f_cur, s_cur)]
                st_he.append(T0[t_cur])
        for cyc in abs_cycles[1:]:
            f_u, s_u0 = he_actual[cyc[0]]  # type: ignore[misc]
            if f_u not in indep_real:
                gamma_cov.append(1)
                cov_faces_ordered.append(f_u)
                rho_cov_raw.append(s_u0)
            else:
                gamma_cov.append(0)
                indep_faces_ordered.append(f_u)
                rho_indep_by_idx.append(s_u0)

    W_concat = "".join(words)
    M_indep = len(indep_faces_ordered)
    s_cov = len(cov_faces_ordered)
    F_cov = sorted(cov_faces_ordered)
    pos_fcov = {f: i for i, f in enumerate(F_cov)}
    sigma_cov = [pos_fcov[f] for f in cov_faces_ordered]
    rho_cov = list(rho_cov_raw)

    _, J_by_w = install_cover_and_extract_Jw(
        faces, tau_dart, beta_start, F_roots, W_concat, delta_end, gamma_cov, F_cov, sigma_cov, rho_cov
    )
    pi_C_set = set(F_roots) | set(F_cov)
    F_rem = sorted(f for f in range(f_cnt) if f not in pi_C_set and len(per_face_slots[f]) >= 1)
    frem_idx = {f: i for i, f in enumerate(F_rem)}

    side_darts: list[list[int]] = [[d for iv in J_by_w[w_i] for d in iv] for w_i in range(M_indep)]
    side_darts.extend([d for sl in per_face_slots[f] for d in sl] for f in F_rem)
    var_sides = [(w_i, M_indep + frem_idx[indep_faces_ordered[w_i]]) for w_i in range(M_indep)]

    e_adj_I, seeds_ord, loc_rec, wb_rec, poly_rec, h4_targs, h68_targs = reduce_two_sided_system_round5(
        U,
        T,
        sigma_cyc,
        side_darts,
        var_sides,
        over_f2,
        need_wb_mate=True,
        prefer_poly_on_tie=prefer_poly_on_tie,
        enforce_map_caps=True,
    )
    seed_set = set(seeds_ord)
    seed_mask_I = [1 if w_i in seed_set else 0 for w_i in range(M_indep)]
    seed_faces_ordered = [indep_faces_ordered[w_i] for w_i in seeds_ord]
    F_seed_I = sorted(seed_faces_ordered)
    pos_fseed = {f: i for i, f in enumerate(F_seed_I)}
    sigma_seed_I = [pos_fseed[f] for f in seed_faces_ordered]

    side_of_dart = {d: s_i for s_i, ds in enumerate(side_darts) for d in ds}
    rho_adj_I = []
    for idx_e in e_adj_I:
        z, uz = u_edges[idx_e]
        sz, suz = side_of_dart[z], side_of_dart[uz]
        w_i = sz if sz < M_indep else suz
        rho_adj_I.append(rho_indep_by_idx[w_i])
    rho_seed_I = [rho_indep_by_idx[w_i] for w_i in seeds_ord]
    rho_h68_I = [rho_indep_by_idx[h68_targs[w_i]] for w_i in seeds_ord if w_i in h68_targs]
    rho_h4_I = [rho_indep_by_idx[h4_targs[u_s]] for u_s in loc_rec[2]]

    # Verify Kraft leaf rotation product <= 2^(6n) and factorial floor bound:
    used_rot_faces = list(cov_faces_ordered)
    for idx_e in e_adj_I:
        z, uz = u_edges[idx_e]
        sz, suz = side_of_dart[z], side_of_dart[uz]
        used_rot_faces.append(indep_faces_ordered[sz if sz < M_indep else suz])
    used_rot_faces.extend(indep_faces_ordered[w_i] for w_i in seeds_ord)
    used_rot_faces.extend(indep_faces_ordered[h68_targs[w_i]] for w_i in seeds_ord if w_i in h68_targs)
    used_rot_faces.extend(indep_faces_ordered[h4_targs[u_s]] for u_s in loc_rec[2])
    check(len(used_rot_faces) == len(set(used_rot_faces)) and not (set(used_rot_faces) & set(F_roots)))
    rot_prod = 1
    for f in used_rot_faces:
        rot_prod *= len(per_face_slots[f])
    check(rot_prod <= 2 ** (6 * n))

    s_glob = len(seeds_ord)
    if use_four_color:
        check(s_cov + s_glob <= (18587 * n + 15682) // 21492)
    else:
        check(s_cov + s_glob <= (4792 * n + 4211) // 5373)

    code = (
        tau_dart,
        beta_start,
        sigma_cyc,
        F_roots,
        W_concat,
        delta_end,
        gamma_cov,
        F_cov,
        sigma_cov,
        rho_cov,
        e_adj_I,
        rho_adj_I,
        seed_mask_I,
        F_seed_I,
        sigma_seed_I,
        rho_seed_I,
        loc_rec,
        rho_h68_I,
        rho_h4_I,
        wb_rec,
        poly_rec,
    )
    return code, s_cov, s_glob


def decode_thm3_unconditional(A: list[int], U: list[int], code) -> list[int]:
    (
        tau_dart,
        beta_start,
        sigma_cyc,
        F_roots,
        W_concat,
        delta_end,
        gamma_cov,
        F_cov,
        sigma_cov,
        rho_cov,
        e_adj_I,
        rho_adj_I,
        seed_mask_I,
        F_seed_I,
        sigma_seed_I,
        rho_seed_I,
        loc_rec,
        rho_h68_I,
        rho_h4_I,
        wb_rec,
        poly_rec,
    ) = code
    F_H2, S_H2, F_H4, S_H4, alpha_loc, S_H68 = loc_rec
    n_darts = len(A)
    _, faces, _ = compute_faces(A, U)
    f_cnt = len(faces)
    _, per_face_slots = reconstruct_bundle_intervals_from_masks(faces, tau_dart, beta_start)
    T_rec, J_by_w = install_cover_and_extract_Jw(
        faces, tau_dart, beta_start, F_roots, W_concat, delta_end, gamma_cov, F_cov, sigma_cov, rho_cov
    )
    M_indep = len(J_by_w)
    pi_C_set = set(F_roots) | set(F_cov)
    F_rem = sorted(f for f in range(f_cnt) if f not in pi_C_set and len(per_face_slots[f]) >= 1)
    frem_idx = {f: i for i, f in enumerate(F_rem)}

    side_darts: list[list[int]] = []
    jw_slot_of_dart: dict[int, tuple[int, int]] = {}
    for w_i in range(M_indep):
        ds_w = []
        for t_i, iv in enumerate(J_by_w[w_i]):
            for d in iv:
                jw_slot_of_dart[d] = (w_i, t_i)
                ds_w.append(d)
        side_darts.append(ds_w)
    frem_slot_of_dart: dict[int, tuple[int, int]] = {}
    for f in F_rem:
        ds_f = []
        for s_i, sl in enumerate(per_face_slots[f]):
            for d in sl:
                frem_slot_of_dart[d] = (f, s_i)
                ds_f.append(d)
        side_darts.append(ds_f)

    side_of_dart = {d: s_i for s_i, ds in enumerate(side_darts) for d in ds}
    u_edges = [(z, U[z]) for z in range(n_darts) if z < U[z]]
    cyc_set = {d for idx_e, pr in enumerate(u_edges) if sigma_cyc[idx_e] for d in pr}
    d_cyc = [sorted(d for d in ds if d in cyc_set) for ds in side_darts]

    def install_w_face_with_rho(w_i: int, f_actual: int, rho_val: int) -> bool:
        d_w = len(J_by_w[w_i])
        first_iv = J_by_w[w_i][0]
        first_sl = per_face_slots[f_actual][rho_val % d_w]
        if T_rec[first_iv[0]] is not None:
            check(T_rec[first_iv[0]] == first_sl[-1])
            return False
        for t_i in range(d_w):
            iva = J_by_w[w_i][t_i]
            ivb = per_face_slots[f_actual][(rho_val + t_i) % d_w]
            k = len(iva)
            for r in range(k):
                T_rec[iva[r]], T_rec[ivb[k - 1 - r]] = ivb[k - 1 - r], iva[r]
        return True

    def install_from_two_sides(sa: int, sb: int, opt_rho: int | None) -> bool:
        s0, s1 = (sa, sb) if sa < sb else (sb, sa)
        check(s0 < M_indep <= s1 and opt_rho is not None)
        return install_w_face_with_rho(s0, F_rem[s1 - M_indep], int(opt_rho))

    def install_from_ci_dart_pair(dx: int, dy: int) -> bool:
        if dx in jw_slot_of_dart and dy in frem_slot_of_dart:
            w_i, t_i = jw_slot_of_dart[dx]
            f_act, s_i = frem_slot_of_dart[dy]
            return install_w_face_with_rho(w_i, f_act, (s_i - t_i) % len(J_by_w[w_i]))
        if dy in jw_slot_of_dart and dx in frem_slot_of_dart:
            w_i, t_i = jw_slot_of_dart[dy]
            f_act, s_i = frem_slot_of_dart[dx]
            return install_w_face_with_rho(w_i, f_act, (s_i - t_i) % len(J_by_w[w_i]))
        return False

    for idx_e, rho_val in zip(e_adj_I, rho_adj_I):
        z, uz = u_edges[idx_e]
        install_from_two_sides(side_of_dart[z], side_of_dart[uz], rho_val)

    s_h2_set = set(S_H2)
    cur_h2 = 0
    for u_s in F_H2:
        L = len(d_cyc[u_s])
        picks = [i for i in range(L) if (cur_h2 + i) in s_h2_set]
        check(len(picks) == 2)
        install_from_ci_dart_pair(U[d_cyc[u_s][picks[0]]], U[d_cyc[u_s][picks[1]]])
        cur_h2 += L

    seeds_w = [w_i for w_i, bit in enumerate(seed_mask_I) if bit == 1]
    s_h68_set = set(S_H68)
    cur_h68 = 0
    it_h68 = iter(rho_h68_I)
    for w_i, sig_i, rho_s, a_flag in zip(seeds_w, sigma_seed_I, rho_seed_I, alpha_loc):
        f_act = F_seed_I[sig_i]
        install_w_face_with_rho(w_i, f_act, rho_s)
        if a_flag:
            sa, sb = w_i, M_indep + frem_idx[f_act]
            comb_d = d_cyc[sa] + d_cyc[sb]
            L = len(comb_d)
            picks = [i for i in range(L) if (cur_h68 + i) in s_h68_set]
            check(len(picks) == 2)
            install_from_two_sides(side_of_dart[U[comb_d[picks[0]]]], side_of_dart[U[comb_d[picks[1]]]], next(it_h68))
            cur_h68 += L

    s_h4_set = set(S_H4)
    cur_h4 = 0
    pending_h4: list[tuple[int, int, int, int | None]] = []
    for u_s, rho_val in zip(F_H4, rho_h4_I):
        L2 = 2 * len(d_cyc[u_s])
        picks = [i for i in range(L2) if (cur_h4 + i) in s_h4_set]
        check(len(picks) == 2)
        pending_h4.append((u_s, picks[0], picks[1], rho_val))
        cur_h4 += L2

    replay_unnamed_confluent_closure(
        U,
        T_rec,
        u_edges,
        sigma_cyc,
        side_darts,
        side_of_dart,
        d_cyc,
        pending_h4,
        wb_rec,
        poly_rec,
        install_from_ci_dart_pair,
        install_from_two_sides,
        need_wb_mate=True,
    )
    check(all(v is not None for v in T_rec))
    return [int(v) for v in T_rec]


def encode_thm3_threemode(A: list[int], U: list[int], T: list[int], over_f2: bool, use_four_color: bool = True):
    c0, c1_cnt, s0 = encode_thm2_superface(A, U, T, over_f2)
    c1, b1_cnt, s1 = encode_thm2_bundles(A, U, T, over_f2, tree_mode=False)
    c2, scov2, s2 = encode_thm3_unconditional(A, U, T, over_f2, use_four_color=use_four_color)
    costs = [(c1_cnt + s0, 0, c0), (b1_cnt + s1, 1, c1), (scov2 + s2, 2, c2)]
    best_cost, best_mode, best_payload = min(costs, key=lambda x: (x[0], x[1]))
    return (best_mode, best_payload), best_cost


def decode_thm3_threemode(A: list[int], U: list[int], mode_code) -> list[int]:
    mode, payload = mode_code
    if mode == 0:
        return decode_thm2_superface(A, U, payload)
    if mode == 1:
        return decode_thm2_bundles(A, U, payload, tree_mode=False)
    check(mode == 2)
    return decode_thm3_unconditional(A, U, payload)


# ---------------------------------------------------------------------------
# Suite 4: End-to-End Unnamed Decoder Round Trips (Synthetic Cores + Plane Maps)
# ---------------------------------------------------------------------------


def cubic_from_dual_tris(n_dual_v: int, dual_tris: list[list[int]]):
    dual_edge_to_dart: dict[tuple[int, int], int] = {}
    n_darts = 3 * len(dual_tris)
    A_ccw = [0] * n_darts
    A_cw = [0] * n_darts
    for v_idx, (fa, fb, fc) in enumerate(dual_tris):
        d0, d1, d2 = 3 * v_idx, 3 * v_idx + 1, 3 * v_idx + 2
        for (x, y), d in (((fa, fb), d0), ((fb, fc), d1), ((fc, fa), d2)):
            dual_edge_to_dart[(x, y)] = d
        A_ccw[d0], A_ccw[d1], A_ccw[d2] = d1, d2, d0
        A_cw[d0], A_cw[d2], A_cw[d1] = d2, d1, d0
    U = [dual_edge_to_dart[(y, x)] for (x, y), _ in sorted(dual_edge_to_dart.items(), key=lambda kv: kv[1])]
    A = A_ccw
    F, f_list, face_of = compute_faces(A, U)
    if len(f_list) != n_dual_v:
        A = A_cw
        F, f_list, face_of = compute_faces(A, U)
    check(len(f_list) == n_dual_v)
    dart_to_de = {d: (x, y) for (x, y), d in dual_edge_to_dart.items()}
    dual_v_of_face = {}
    for fid, cyc in enumerate(f_list):
        xs = {dart_to_de[d][0] for d in cyc}
        ys = {dart_to_de[d][1] for d in cyc}
        dual_v_of_face[fid] = next(iter(xs)) if len(xs) == 1 else next(iter(ys))

    def dart_on_dv(dv_here: int, dv_nb: int) -> int:
        d1 = dual_edge_to_dart[(dv_here, dv_nb)]
        return d1 if dual_v_of_face[face_of[d1]] == dv_here else dual_edge_to_dart[(dv_nb, dv_here)]

    return A, U, F, dart_on_dv


def build_oct_closed_form(k: int) -> tuple[list[int], list[int], list[int]]:
    base_oct = [[0, 5, 2], [0, 2, 3], [0, 3, 4], [0, 4, 5], [1, 5, 4], [1, 4, 3], [1, 3, 2], [1, 2, 5]]
    dual_tris = []
    for c in range(k):
        sh = 6 * c
        for t in base_oct:
            if c < k - 1 and t in ([0, 2, 3], [0, 3, 4]):
                continue
            if c > 0 and t in ([1, 5, 4], [1, 4, 3]):
                continue
            dual_tris.append([sh + u for u in t])
    for c in range(k - 1):
        sc, sd = 6 * c, 6 * (c + 1)
        X = [sc + 0, sc + 2, sc + 3, sc + 4]
        Y = [sd + 1, sd + 3, sd + 4, sd + 5]
        for i in range(4):
            ip = (i + 1) % 4
            dual_tris.append([X[i], X[ip], Y[i]])
            dual_tris.append([Y[ip], Y[i], X[ip]])
    A, U, F, dart_on_dv = cubic_from_dual_tris(6 * k, dual_tris)
    n_darts = len(A)
    T = list(range(n_darts))

    def pair_t(da: int, db: int) -> None:
        T[da], T[db] = db, da

    for c in range(k):
        sh = 6 * c
        pair_t(dart_on_dv(sh + 0, sh + 4), dart_on_dv(sh + 1, sh + 5))
        pair_t(dart_on_dv(sh + 4, sh + 0), dart_on_dv(sh + 2, sh + 3))
        pair_t(dart_on_dv(sh + 3, sh + 2), dart_on_dv(sh + 5, sh + 1))
        pair_t(dart_on_dv(sh + 0, sh + 2), dart_on_dv(sh + 1, sh + 3))
        pair_t(dart_on_dv(sh + 2, sh + 0), dart_on_dv(sh + 4, sh + 5))
        pair_t(dart_on_dv(sh + 5, sh + 4), dart_on_dv(sh + 3, sh + 1))
        pair_t(dart_on_dv(sh + 1, sh + 2), dart_on_dv(sh + 0, sh + 5))
        pair_t(dart_on_dv(sh + 2, sh + 1), dart_on_dv(sh + 4, sh + 3))
        pair_t(dart_on_dv(sh + 3, sh + 4), dart_on_dv(sh + 5, sh + 0))
    for c in range(k - 1):
        sc, sd = 6 * c, 6 * (c + 1)
        in_1c = dart_on_dv(1, 4) if c == 0 else dart_on_dv(sc + 1, 6 * (c - 1) + 0)
        pair_t(in_1c, dart_on_dv(sc + 0, sd + 5))
        pair_t(dart_on_dv(sd + 5, sc + 0), dart_on_dv(sd + 5, sc + 4))
        pair_t(dart_on_dv(sc + 5, sc + 2), dart_on_dv(sc + 3, sd + 4))
        pair_t(dart_on_dv(sd + 4, sc + 3), dart_on_dv(sd + 4, sc + 4))
        pair_t(dart_on_dv(sc + 2, sd + 1), dart_on_dv(sc + 2, sd + 3))
        pair_t(dart_on_dv(sd + 3, sc + 2), dart_on_dv(sd + 3, sc + 3))
    sk = 6 * (k - 1)
    in_last = dart_on_dv(1, 4) if k == 1 else dart_on_dv(sk + 1, 6 * (k - 2) + 0)
    pair_t(in_last, dart_on_dv(sk + 0, sk + 3))
    pair_t(dart_on_dv(sk + 3, sk + 0), dart_on_dv(sk + 5, sk + 2))
    check(cyc_count([F[T[d]] for d in range(n_darts)]) == 5 * (3 * k - 1) + 1)
    return A, U, T


def run_suite_4_unnamed_round_trip_decoders() -> None:
    branch_hits: set[str] = set()

    # 1. Test Sasha's 11-variable polygon-splice core ("abx","bcx","uva","vwb","wuc","bde","Dcf","ceg","efa","fgb","gad")
    #    across 24 random dart/side/rotation relabellings, exercising BOTH random-order and spliced-polygon decoders!
    rows_11 = "abcdefguvwx"
    words_11_str = ("abx", "bcx", "uva", "vwb", "wuc", "bde", "Dcf", "ceg", "efa", "fgb", "gad")
    words_11 = [tuple((rows_11.index(ch.lower()), -1 if ch.isupper() else 1) for ch in w) for w in words_11_str]
    for seed in range(24):
        w_test = words_11 if seed < 16 else (words_11 + [((11, 1), (3, 1), (7, 1))])
        n_v_test = 11 if seed < 16 else 12
        U11, T11, sig11, sd11, vs11 = build_synthetic_two_sided_table_from_words(w_test, 1100 + seed)
        side_set = {d for ds in sd11 for d in ds}
        known_non = {d: T11[d] for d in range(len(U11)) if d not in side_set}
        for pref_poly in (False, True):
            code11, sg11 = encode_standalone_two_sided(
                U11, T11, sig11, sd11, vs11, over_f2=False, prefer_poly_on_tie=pref_poly, branch_hits=branch_hits
            )
            check(sg11 <= (2468 * n_v_test) // 5373)
            rec11 = decode_standalone_two_sided(U11, known_non, sig11, sd11, code11)
            check(rec11 == T11)

    # 2. Construct an explicit two-sided dart table where:
    #    (a) R_wb (exceptional wing-pair bowtie {u, w, y1}, {u, w, y2}, {y1, y2} + a known third band k0!) fires non-vacuously!
    #        Specifically: known self-adjacent variable k0 = 0 (crossed twice in opposite directions or adjacent U-edge),
    #        exceptional bowtie block on {1, 2, 3, 4}: (1,2,3) [+1,+1,+1], (1,2,4) [+1,+1,+1], (3,4,0) [+1,-1,+1] (det on {2,3,4} is +-2!),
    #        plus an independent 8-variable H_8 core on {5..12} AND a peeled degree-1 row 13 on (13, 5, 6)!
    h8 = [(0, 3, 4), (3, 5, 7), (0, 1, 6), (0, 2, 7), (2, 5, 6), (1, 4, 5), (1, 2, 3), (4, 6, 7)]

    def build_wing_bowtie_plus_core_table(seed: int):
        # 13 two-sided variables: 0=u (deg 3), 1=w (deg 2), 2=y1 (deg 2), 3=y2 (deg 2), 4..11 = H_8, 12 = deg-1 row
        tri_specs: list[list[tuple[int | None, int]]] = [
            [(0, 1), (1, 1), (2, 1)],      # {u, w, y1}
            [(0, 1), (1, 1), (3, 1)],      # {u, w, y2}
            [(2, 1), (3, 1), (None, 1)],   # {y1, y2} + 1 known non-side band (det on {w, y1, y2} is -2)
            [(0, 1), (4, 1), (6, 1)],      # 3rd column on hinge u=0 linking into H_8 (gives full Q-rank 13!)
            [(12, 1), (4, 1), (5, 1)],     # degree-1 row 12 attached to H_8 (peeled provisionally & finally)
        ]
        for a, b, c in h8:
            tri_specs.append([(4 + a, 1), (4 + b, 1), (4 + c, 1)])
        n_vars = 13
        n_cols = len(tri_specs)
        total_darts = 6 * (n_cols + 2)
        rng = random.Random(seed)
        labels = list(range(total_darts))
        rng.shuffle(labels)
        s_ids = list(range(2 * n_vars))
        rng.shuffle(s_ids)
        vs_raw = [(s_ids[2 * i], s_ids[2 * i + 1]) for i in range(n_vars)]
        U_w = list(range(total_darts))
        T_w = list(range(total_darts))
        sd_map: dict[int, list[int]] = {s: [] for s in range(2 * n_vars)}
        for ci, spec in enumerate(tri_specs):
            ds = labels[6 * ci : 6 * ci + 6]
            for pos, (vid, sgn) in enumerate(spec):
                ad, bd = ds[2 * pos], ds[2 * pos + 1]
                cd = ds[(2 * pos + 2) % 6]
                T_w[ad], T_w[bd] = bd, ad
                U_w[bd], U_w[cd] = cd, bd
                if vid is not None:
                    sp, sm = vs_raw[vid]
                    dp, dm = (ad, bd) if sgn > 0 else (bd, ad)
                    sd_map[sp].append(dp)
                    sd_map[sm].insert(0, dm)
        for st in range(6 * n_cols, total_darts, 6):
            ad, bd, cd, dd, ed, fd = labels[st : st + 6]
            for x, y in ((ad, bd), (cd, dd), (ed, fd)):
                U_w[x], U_w[y] = y, x
            for x, y in ((bd, cd), (dd, ed)):
                T_w[x], T_w[y] = y, x
        sd_out = []
        for s in range(2 * n_vars):
            lst = sd_map[s]
            if lst:
                r = rng.randrange(len(lst))
                lst = lst[r:] + lst[:r]
            sd_out.append(lst)
        vs_out = sorted((min(a, b), max(a, b)) for a, b in vs_raw)
        ue = [(z, U_w[z]) for z in range(total_darts) if z < U_w[z]]
        cset = {d for c in ut_components(U_w, T_w) if len(c) == 6 and all(T_w[d] != d for d in c) for d in c}
        sig = [1 if z in cset else 0 for z, _ in ue]
        return U_w, T_w, sig, sd_out, vs_out

    for seed in range(12):
        Uw, Tw, sigw, sdw, vsw = build_wing_bowtie_plus_core_table(2200 + seed)
        sset = {d for ds in sdw for d in ds}
        kn_non = {d: Tw[d] for d in range(len(Uw)) if d not in sset}
        code_w, sg_w = encode_standalone_two_sided(Uw, Tw, sigw, sdw, vsw, over_f2=False, prefer_poly_on_tie=(seed % 2 == 1), branch_hits=branch_hits)
        # 1 seed on wing-pair bowtie (closes 4, turning {0,4,6} into a weight-2 column {4,6} on H_8!) + 2 seeds on H_8 + 0 on peeled row 12 = 3 <= 5!
        check(sg_w == 3 and sg_w <= (2468 * 13) // 5373)
        rec_Tw = decode_standalone_two_sided(Uw, kn_non, sigw, sdw, code_w)
        check(rec_Tw == Tw)
        # Also test offset-free aligned bundle mode (need_wb_mate=False) on the same wing-pair bowtie table:
        sdw_aligned = [list(ds) for ds in sdw]
        for sa, sb in vsw:
            sdw_aligned[sb] = [Tw[d] for d in reversed(sdw_aligned[sa])]
        code_wa, sg_wa = encode_standalone_two_sided(
            Uw, Tw, sigw, sdw_aligned, vsw, over_f2=False, prefer_poly_on_tie=False, need_wb_mate=False, branch_hits=branch_hits
        )
        check(sg_wa == 3 and not code_wa[8][3], "Aligned need_wb_mate=False mode must omit S_wb_mate")
        rec_Twa = decode_standalone_two_sided(Uw, kn_non, sigw, sdw_aligned, code_wa, need_wb_mate=False)
        check(rec_Twa == Tw)

    # 2b. Explicit 13-variable 2-for-5 Rule G2 witness ({0,1,2},{0,2,3},{0,3,4} + {1,5,6},{4,7,8} + H_8 on 5..12):
    g2_words: list[tuple[tuple[int, int], ...]] = [
        ((0, 1), (1, 1), (2, 1)),
        ((0, 1), (2, 1), (3, 1)),
        ((0, 1), (3, 1), (4, 1)),
        ((1, 1), (5, 1), (6, 1)),
        ((4, 1), (7, 1), (8, 1)),
    ] + [((5 + a, 1), (5 + b, 1), (5 + c, 1)) for a, b, c in h8]
    for over_f2_g2 in (True, False):
        Ug2, Tg2, sig_g2, sd_g2, vs_g2 = build_synthetic_two_sided_table_from_words(g2_words, 2900 + int(over_f2_g2))
        sset_g2 = {d for ds in sd_g2 for d in ds}
        kn_g2 = {d: Tg2[d] for d in range(len(Ug2)) if d not in sset_g2}
        g2_sub: set[str] = set()
        code_g2, sg_g2 = encode_standalone_two_sided(Ug2, Tg2, sig_g2, sd_g2, vs_g2, over_f2=over_f2_g2, branch_hits=g2_sub)
        check("step_G2" in g2_sub and sg_g2 <= (2468 * 13) // 5373)
        branch_hits.update(g2_sub)
        check(decode_standalone_two_sided(Ug2, kn_g2, sig_g2, sd_g2, code_g2) == Tg2)

    # 3. Degree-2-rich 12-variable reduced core where |S_poly| = 2 < r_min_bootstrap = 3 strictly wins:
    poly_win_12: list[tuple[tuple[int, int], ...]] = [
        ((0, 1), (1, 1), (3, 1)),
        ((3, -1), (2, 1), (4, 1)),
        ((4, -1), (0, 1), (5, 1)),
        ((5, -1), (1, 1), (2, 1)),
        ((1, 1), (2, 1), (6, 1)),
        ((6, -1), (0, 1), (7, 1)),
        ((7, -1), (1, -1), (8, 1)),
        ((8, -1), (2, 1), (0, 1)),
        ((2, 1), (0, 1), (9, 1)),
        ((9, -1), (1, 1), (10, 1)),
        ((10, -1), (2, -1), (11, 1)),
        ((11, -1), (0, 1), (1, 1)),
    ]
    edges_12 = [tuple(sorted(v for v, _ in w)) for w in poly_win_12]
    check(valid_core_sub(12, edges_12), "12-variable degree-2-rich core failed (C1)-(C3)")
    # Polygon branch uses at most 3 - 1 = 2 seeds on 12 variables (2/12 = 1/6 = 0.1667 << r_min_bootstrap >= 3)!!
    check(min_seed_size(12, edges_12) >= 3)
    for seed in range(8):
        Up, Tp, sigp, sdp, vsp = build_synthetic_two_sided_table_from_words(poly_win_12, 3300 + seed)
        sset_p = {d for ds in sdp for d in ds}
        kn_p = {d: Tp[d] for d in range(len(Up)) if d not in sset_p}
        code_p, sg_p = encode_standalone_two_sided(Up, Tp, sigp, sdp, vsp, over_f2=False, prefer_poly_on_tie=False, branch_hits=branch_hits)
        check(sg_p == 2 and code_p[9][0] == 1, f"Expected polygon branch to strictly beat bootstrap with 2 seeds, got sg={sg_p}, use_poly={code_p[9][0]}")
        rec_Tp = decode_standalone_two_sided(Up, kn_p, sigp, sdp, code_p)
        check(rec_Tp == Tp)

    # 3b. 42-vertex minimum-degree-5 geodesic icosahedron exercising actual Kempe 5-coloring chain swaps:
    ico_tris = [
        (0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11),
        (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6), (7, 1, 8),
        (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9),
        (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1),
    ]
    mid_id: dict[tuple[int, int], int] = {}
    nxt_v = 12
    sub_tris: list[tuple[int, int, int]] = []
    for a, b, c in ico_tris:
        mids = []
        for x, y in ((a, b), (b, c), (c, a)):
            pr = (min(x, y), max(x, y))
            if pr not in mid_id:
                mid_id[pr] = nxt_v
                nxt_v += 1
            mids.append(mid_id[pr])
        mab, mbc, mca = mids
        sub_tris.extend([(a, mab, mca), (b, mbc, mab), (c, mca, mbc), (mab, mbc, mca)])
    next_around: dict[int, dict[int, int]] = {v: {} for v in range(42)}
    for a, b, c in sub_tris:
        next_around[a][b] = c
        next_around[b][c] = a
        next_around[c][a] = b
    cyc42: dict[int, list[int]] = {}
    for v in range(42):
        nbs = next_around[v]
        st_v = min(nbs.keys())
        cyc_v = []
        cur_v = st_v
        for _ in range(len(nbs)):
            cyc_v.append(cur_v)
            cur_v = nbs[cur_v]
        cyc42[v] = cyc_v
    v42 = list(range(42))
    adj42 = {u: set(cyc42[u]) for u in v42}
    rng_k = random.Random(20261211)
    tot_swaps42 = 0
    for _ in range(25):
        perm = list(v42)
        rng_k.shuffle(perm)
        cyc_p = {perm[u]: [perm[w] for w in cyc42[u]] for u in v42}
        _, sw = kempe_5color_planar(v42, cyc_p)
        tot_swaps42 += sw
    check(tot_swaps42 >= 1, "Expected >= 1 Kempe chain swap on min-degree-5 geodesic icosahedron")
    check(len(greedy_caro_wei_independent_set(v42, adj42)) >= 1 and len(exact_4color_planar(v42, adj42)) == 42)

    # 4. Native connected oriented plane maps G = (A, U) across Theorem 2(1)-(3) and Theorem 3(1)-(3),
    #    including Q_3 S^3 multi-face (c_1 in {1, 2}, s_cov >= 1) and cyclic-bundle (b_1 in {1, 2}) tables:
    #    - Welded octahedra G_{3k-1}^oct (k = 1, 2, 3: cube Q_3 at k=1, H_6 cores at k=2,3)
    #    - Native 36-dart square antiprism G_3^ap (H_8(a) K_4^(3) core, Sasha's verify_signed_planar_dipole_cycles.py)
    #    - Native 12-dart H_2 static bridge witness
    #    - Native 36-dart H_4 dynamic relay K_{2,2} witness
    #    - Native 48-dart pentagonal-antiprism H_8(b) opposite-sign bowtie witness
    A_ap = [d - d % 3 + (d + 1) % 3 for d in range(36)]
    U_ap = [14, 5, 32, 20, 26, 1, 33, 9, 15, 7, 27, 21, 34, 17, 0, 8, 18, 13, 16, 23, 3, 11, 24, 19, 22, 29, 4, 10, 30, 25, 28, 35, 2, 6, 12, 31]
    T_ap = [30, 15, 3, 2, 18, 27, 16, 32, 10, 20, 8, 28, 29, 35, 14, 1, 6, 24, 4, 34, 9, 21, 31, 25, 17, 23, 26, 5, 11, 12, 0, 22, 7, 33, 19, 13]

    A_h2 = [5, 2, 1, 0, 3, 9, 4, 7, 6, 10, 8, 11]
    U_h2 = [x ^ 1 for x in range(12)]
    T_h2 = [10, 5, 9, 6, 11, 1, 3, 8, 7, 2, 0, 4]

    A_h4 = [1, 2, 0, 4, 5, 3, 7, 8, 6, 10, 11, 9, 13, 14, 12, 16, 17, 15, 19, 20, 18, 22, 23, 21, 25, 26, 24, 28, 29, 27, 31, 32, 30, 34, 35, 33]
    U_h4 = [3, 14, 18, 0, 16, 10, 26, 30, 11, 28, 5, 8, 27, 34, 1, 24, 4, 20, 2, 23, 17, 33, 25, 19, 15, 22, 6, 12, 9, 32, 7, 35, 29, 21, 13, 31]
    T_h4 = [1, 0, 31, 34, 11, 23, 17, 10, 8, 33, 7, 4, 16, 14, 13, 28, 12, 6, 18, 30, 29, 24, 35, 5, 21, 25, 32, 27, 15, 20, 19, 2, 26, 9, 3, 22]

    X5 = [0, 2, 4, 1, 6]
    Y5 = [5, 9, 7, 3, 8]
    tris_5 = [[0, 2, 6], [2, 4, 6], [4, 1, 6], [7, 8, 3], [7, 5, 8], [7, 9, 5]]
    for i in range(5):
        ip = (i + 1) % 5
        tris_5.append([X5[i], Y5[i], X5[ip]])
        tris_5.append([Y5[i], Y5[ip], X5[ip]])
    A_h8b, U_h8b, _, _ = cubic_from_dual_tris(10, tris_5)
    T_h8b = [5, 1, 6, 18, 4, 0, 2, 27, 45, 13, 19, 40, 32, 9, 14, 47, 28, 44, 3, 10, 31, 21, 33, 25, 42, 23, 36, 7, 16, 39, 37, 20, 12, 22, 46, 35, 26, 30, 43, 29, 11, 41, 24, 38, 17, 8, 34, 15]

    A_cube = [1, 2, 0, 4, 5, 3, 7, 8, 6, 10, 11, 9, 13, 14, 12, 16, 17, 15, 19, 20, 18, 22, 23, 21]
    U_cube = [11, 22, 3, 2, 19, 6, 5, 16, 9, 8, 13, 0, 23, 10, 15, 14, 7, 18, 17, 4, 21, 20, 1, 12]
    T_cube_123 = [22, 6, 14, 4, 3, 11, 1, 21, 8, 13, 12, 5, 10, 9, 2, 19, 18, 20, 16, 15, 17, 7, 0, 23]
    T_cube_114 = [22, 19, 6, 17, 11, 18, 2, 15, 8, 13, 12, 4, 10, 9, 20, 7, 21, 3, 5, 1, 14, 16, 0, 23]
    T_cube_b1_1 = [22, 4, 5, 18, 1, 2, 17, 15, 8, 13, 12, 19, 10, 9, 20, 7, 21, 6, 3, 11, 14, 16, 0, 23]
    T_cube_b1_2 = [22, 4, 18, 5, 1, 3, 17, 15, 8, 13, 12, 19, 10, 9, 20, 7, 21, 6, 2, 11, 14, 16, 0, 23]

    native_fixtures = [
        ("G_2^oct (H_6 Q-core)", *build_oct_closed_form(1), [False]),
        ("G_5^oct (H_6 Q-core)", *build_oct_closed_form(2), [False]),
        ("G_8^oct (H_6 Q-core)", *build_oct_closed_form(3), [False]),
        ("G_3^ap (H_8a K_4^3)", A_ap, U_ap, T_ap, [True, False]),
        ("12-dart H_2 bridge", A_h2, U_h2, T_h2, [True, False]),
        ("36-dart H_4 relay", A_h4, U_h4, T_h4, [False]),
        ("48-dart H_8b bowtie", A_h8b, U_h8b, T_h8b, [False]),
        ("Q_3 S^3 multi-face (1,2,3)", A_cube, U_cube, T_cube_123, [True, False]),
        ("Q_3 S^3 multi-face (1,1,4)", A_cube, U_cube, T_cube_114, [True, False]),
        ("Q_3 S^3 cyclic bundle b_1=1", A_cube, U_cube, T_cube_b1_1, [True, False]),
        ("Q_3 S^3 cyclic bundle b_1=2", A_cube, U_cube, T_cube_b1_2, [True, False]),
    ]

    max_c1_seen = 0
    max_b1_seen = 0
    max_scov_seen = 0
    for label, A_m, U_m, T_m, f2_modes in native_fixtures:
        for over_f2 in f2_modes:
            c_sf, c1_v, _ = encode_thm2_superface(A_m, U_m, T_m, over_f2, branch_hits=branch_hits)
            check(decode_thm2_superface(A_m, U_m, c_sf) == T_m, f"Theorem 2(1)-(2) failed on {label}")
            max_c1_seen = max(max_c1_seen, c1_v)

            c_bn, b1_v, _ = encode_thm2_bundles(A_m, U_m, T_m, over_f2, tree_mode=False)
            check(decode_thm2_bundles(A_m, U_m, c_bn, tree_mode=False) == T_m, f"Theorem 2(3) failed on {label}")
            max_b1_seen = max(max_b1_seen, b1_v)
            if b1_v == 0:
                c_tr, _, _ = encode_thm2_bundles(A_m, U_m, T_m, over_f2, tree_mode=True)
                check(decode_thm2_bundles(A_m, U_m, c_tr, tree_mode=True) == T_m, f"Bundle-forest mode failed on {label}")

            for use_4c in (True, False):
                c_u3, scov_v, _ = encode_thm3_unconditional(A_m, U_m, T_m, over_f2, use_four_color=use_4c)
                check(decode_thm3_unconditional(A_m, U_m, c_u3) == T_m, f"Theorem 3 failed on {label}")
                max_scov_seen = max(max_scov_seen, scov_v)
                c_3m, _ = encode_thm3_threemode(A_m, U_m, T_m, over_f2, use_four_color=use_4c)
                check(decode_thm3_threemode(A_m, U_m, c_3m) == T_m, f"Theorem 3(3) 3-mode failed on {label}")

    check(max_c1_seen >= 2 and max_b1_seen >= 2 and max_scov_seen >= 1, "Failed to exercise c_1>=2, b_1>=2, s_cov>=1")

    # Verify every key preprocessing and core decoder branch fired non-vacuously!
    required_branches = {
        "loc_H2",
        "loc_H4",
        "loc_H6",
        "loc_H8a",
        "loc_H8b",
        "step_G1",
        "step_G2",
        "step_wing_bowtie_Q",
        "peel_deg1",
        "core_poly_splice",
        "core_random_order",
    }
    missing = required_branches - branch_hits
    check(not missing, f"Required decoder branch(es) not exercised: {sorted(missing)}")


def main() -> None:
    run_suite_0_ast_decimals_and_floors()
    c0 = CHECKS_PASSED
    print(f"[Suite 0] AST zero-assert check, exact 18-digit decimals, bit budgets & floors passed ({c0} checks)")

    run_suite_1_link_decomposition_and_integrals()
    c1 = CHECKS_PASSED - c0
    print(f"[Suite 1] All-degree link decomposition, symbolic I_d/J_d integrals & Theorem 1 passed ({c1} checks)")

    run_suite_2_exhaustive_two_hop_subcases()
    c2 = CHECKS_PASSED - c0 - c1
    print(f"[Suite 2] Exhaustive two-hop subcases (L1)-(L3), (H1)-(H3) & double-bowtie d=4 passed ({c2} checks)")

    run_suite_3_proposition1_minimum_cores_and_barriers()
    c3 = CHECKS_PASSED - c0 - c1 - c2
    print(f"[Suite 3] Proposition 1 m<=6 impossibility, exhaustive m=7 Fano & m=8 H_8 barriers passed ({c3} checks)")

    run_suite_4_unnamed_round_trip_decoders()
    c4 = CHECKS_PASSED - c0 - c1 - c2 - c3
    print(f"[Suite 4] Unnamed R_wb + R_poly round-trip decoders across Theorems 1-3 passed ({c4} checks)")

    print(f"ALL VERIFICATION SUITES PASSED: {CHECKS_PASSED} exact checks (0 assert statements).")


if __name__ == "__main__":
    main()
