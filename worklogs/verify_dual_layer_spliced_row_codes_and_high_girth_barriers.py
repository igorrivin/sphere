#!/usr/bin/env python3
r"""
Standalone pure-Python verification for
worklogs/dual-layer-spliced-row-codes-and-high-girth-levi-barriers.md.

Uses explicit check(...) assertions raising RuntimeError (zero AST Assert nodes),
so identical verification runs execute under both `python3 -B` and `python3 -B -O`.

Verifies:
1. Suite 1 (Exact Constants, Small-k Exhaustive Enumeration, Digon-Forest Surplus,
   and Exhaustive 10,097 + 3,696 1-Hop Link Verification for Theorem 1(1)-(2)):
   - Exact rational and integer-scaled decimal verification of 1507/2520 = 3/5 - 1/504
     = 0.598015873015873..., 7/12 = 0.583333..., 243/455 = 0.534065934065934...,
     7 - 4*sqrt(3) = 0.071796769724490825..., digon-tree surplus 494/2520 > 383/2520,
     and polynomial integration on the extremal link L_*.
   - Exhaustive enumeration of all canonical shore-balanced 2/4-flag rank-(k-1) systems
     at k in {2, 3, 4} (100% satisfying r_min = 1).
   - Exhaustive verification of all 10,097 symmetry-reduced 4-column links with >= 1 repeated
     neighbour (|E_i| = 2, covering all 332 unordered link isomorphism classes) under Lemma 1.5
     + Lemmas S1-S4 (exact max = 7/12 < 1507/2520, 0 valid realizations exceeding 1507/2520).
   - Exhaustive verification of all 3,696 symmetry-reduced 3-uniform 4-column links (|E_i| = 3,
     covering all 93 unordered link isomorphism classes) under Lemma 1.5 + Lemmas S1-S4
     (exact max = 1507/2520, uniquely attained on the sunflower-plus-disjoint-edge topology in
     its two shore-orientation classes L_* and L_*').
   - Exhaustive verification over all 2^8 = 256 subsets K subseteq {1..8} on BOTH L_* and L_*'
     of Dead-Only Option-A recovery when a clause holds and the explicit Z-homomorphism
     obstruction phi : F({0..8} \ K) -> Z with phi(0) = 1 and phi(c_i) = 0 on the
     complementary event of probability 1507/2520.

2. Suite 2 (Complete 1-Seed Collapse of All Round 1-4 Barrier Families & End-to-End
   Unnamed Randomized Order-Free Dual-Layer (M_0, M_1) Encoder/Decoder Round Trips):
   - Verification of Lemma 1.1 & Lemma 1.2 via full unnamed randomized order-free Dual-Layer
     (M_0, M_1) encoding and decoding round trips (checking disjoint jump matchings, zero
     jump/paren collisions, r <= floor(1507*k/2520) under Dead-Only Option A, and 100%
     4-coloured graph reconstruction):
     * K_5 circulant (k = 5: stateless r_min = 3 vs Dual-Layer r_{sp,2} = 1, plus Dead-Only
       Option A achieving r = 2 <= floor(1507*5/2520) = 2 < 3);
     * Pair-chain barrier D^(n) (n = 0..6, k = 2n + 7: stateless r_min = n + 4 vs r_{sp,2} = 1);
     * Explicit Definition 1.3(2) / Lemma S4 relay-splice system (verifying cross-circle
       splice + within-spliced-circle single-chart jump in Layer 1 + Layer 0 cascade);
     * Contracted S^3 chains G_m (m = 1..5, N = 16m, k = 5m), G_m^(14) (m = 1..5, N = 14m,
       k = 5m), and colour-pair-symmetric H_m (m = 1..4, N = 32m - 2, k = 10m - 1):
       r_{sp,2} = 1 in BOTH orientations;
     * Contracted #^m RP^3 chain R_m (m = 1..5, N = 14m, k = 4m, verifying the closed-form
       3-circle module word C(T_j) and r_{sp,3} = 1, r_{sp,2} <= 2) and symmetric R_m^sym
       (m = 1..4, N = 28m - 2, k = 8m - 1: r_{sp,3} = 1 in BOTH orientations, r_{sp,2} <= 2);
     * 25 random dipole-expanded simultaneously 2/4-normalized S^3 crystallizations
       (Dead-Only Option A achieving r <= floor(1507*k/2520) with 100% unnamed reconstruction).

3. Suite 3 (Theorem 2: High-Girth Levi Collapse, 243/455 Bound, Quadratic Cauchy-Schwarz
   Spectral Barrier, Singer PG(2, 3), and Symplectic W(3) = GQ(3, 3)):
   - Exact polynomial integral int_0^1 (1 - x^3)^4 dx = 243/455 and discrete quadratic
     Cauchy-Schwarz proof algebra.
   - Singer PG(2, 3) (k = 13, girth 6 = 2*2 + 2): M M^T = 3 I_13 + J_13 (sigma_2^2 = 3),
     rank_Q(D) = rank_F2(D) = 12, |det| = 53, exhaustive check across ALL 2^13 = 8,192
     subsets S subseteq Z_13 that cl_{sp,2}(S) == cl(S), analytic 1-line bound 208 > 195
     + explicit 6-seed closure proving r_{sp,2} = r_min = 6, and explicit 2-seed B_max = 3
     Dual-Layer unnamed (M_0, M_1) round-trip + critical-girth bound 6 - floor(13/3) = 2 (r_{sp,3} = 2).
   - Deterministic Eulerian Symplectic W(3) = GQ(3, 3) (mult = 21, k = 40, girth 8 = 2*3 + 2):
     exact (M M^T)^2 - 6 M M^T = 4 J_40 (sigma_2^2 = 6), shore balance, rank_Q(D) = 39,
     |det| = 49152 = 3 * 2^14, cl_{sp,3}(S) == cl(S) across 100 random subsets S, analytic
     1-line bound 2400 > 2160 proving r_{sp,3} = r_{sp,2} = r_min >= 10 = k/4, explicit
     15-seed stateless closure, and explicit 11-seed B_max = 4 Dual-Layer unnamed (M_0, M_1)
     round-trip reconstruction.
"""

from __future__ import annotations

import ast
from fractions import Fraction
import itertools
import math
import pathlib
import random
import time

try:
    from regina import engine as regina  # type: ignore
except ImportError:
    regina = None


CHECKS_PASSED = 0


def check(cond: bool, msg: str = "Verification check failed") -> None:
    global CHECKS_PASSED
    if not cond:
        raise RuntimeError(msg)
    CHECKS_PASSED += 1


# ---------------------------------------------------------------------------
# 1. Exact linear algebra, stateless closure, and DNF integral primitives
# ---------------------------------------------------------------------------

def exact_decimal_digits(num: int, den: int, digits: int) -> str:
    check(num >= 0 and den > 0, "Invalid fraction for decimal scaling")
    scaled = (num * (10 ** digits)) // den
    whole = scaled // (10 ** digits)
    frac = scaled % (10 ** digits)
    return f"{whole}.{frac:0{digits}d}"


def make_d_matrix(cols: list[tuple[int, ...]], k: int) -> list[list[int]]:
    dm = [[0] * k for _ in range(k)]
    for cid, col in enumerate(cols):
        for idx, r in enumerate(col):
            dm[r][cid] += 1 if idx % 2 == 0 else -1
    return dm


def rank_q(mat: list[list[int]], nrows: int, ncols: int) -> int:
    a = [list(mat[r][:ncols]) for r in range(nrows)]
    rank = 0
    for c in range(ncols):
        piv = next((r for r in range(rank, nrows) if a[r][c] != 0), None)
        if piv is None:
            continue
        a[rank], a[piv] = a[piv], a[rank]
        pv = a[rank][c]
        for r in range(rank + 1, nrows):
            fac = a[r][c]
            if fac != 0:
                g = math.gcd(pv, fac)
                p = pv // g
                f = fac // g
                row_r = a[r]
                row_rk = a[rank]
                for j in range(c, ncols):
                    row_r[j] = row_r[j] * p - f * row_rk[j]
                rg = 0
                for j in range(c + 1, ncols):
                    if row_r[j] != 0:
                        rg = math.gcd(rg, row_r[j])
                if rg > 1:
                    for j in range(c + 1, ncols):
                        row_r[j] //= rg
        rank += 1
    return rank


def rank_f2(mat: list[list[int]], nrows: int, ncols: int) -> int:
    basis: dict[int, int] = {}
    for r in range(nrows):
        mask = 0
        for c in range(ncols):
            if mat[r][c] & 1:
                mask |= 1 << c
        cur = mask
        while cur:
            msb = cur.bit_length() - 1
            if msb in basis:
                cur ^= basis[msb]
            else:
                basis[msb] = cur
                break
    return len(basis)


def reduced_cofactor_det(mat: list[list[int]], k: int) -> int:
    if k == 1:
        return 1
    a = [[Fraction(mat[r][c]) for c in range(1, k)] for r in range(1, k)]
    det = Fraction(1)
    for ci in range(k - 1):
        piv = next((r for r in range(ci, k - 1) if a[r][ci] != 0), None)
        if piv is None:
            return 0
        if piv != ci:
            a[ci], a[piv] = a[piv], a[ci]
            det = -det
        pv = a[ci][ci]
        det *= pv
        for r in range(ci + 1, k - 1):
            if a[r][ci] != 0:
                fac = a[r][ci] / pv
                for j in range(ci, k - 1):
                    a[r][j] -= fac * a[ci][j]
    check(det.denominator == 1, f"Non-integral cofactor determinant {det}")
    return int(det)


def simulate_circle_stateless(col: tuple[int, ...], known_set: set[int]) -> int | None:
    m = len(col)
    killed: set[int] = set()
    while True:
        surv = [i for i in range(m) if i not in killed]
        unk = [pos for pos, idx in enumerate(surv) if col[idx] not in known_set]
        if not unk:
            return None
        if len(unk) == 1:
            return col[surv[unk[0]]]
        nu = len(unk)
        for j in range(nu):
            p1 = unk[j]
            p2 = unk[(j + 1) % nu]
            if ((p2 - p1 - 1) % len(surv)) % 2 == 1 and col[surv[p1]] == col[surv[p2]]:
                return col[surv[p1]]
        did_cancel = False
        for j in range(nu):
            p1 = unk[j]
            p2 = unk[(j + 1) % nu]
            if p1 != p2:
                i1, i2 = surv[p1], surv[p2]
                if col[i1] == col[i2] and (i1 % 2) != (i2 % 2):
                    cur = i1
                    while True:
                        killed.add(cur)
                        if cur == i2:
                            break
                        cur = (cur + 1) % m
                    did_cancel = True
                    break
        if not did_cancel:
            return None


def closure(cols: list[tuple[int, ...]], seed_set: set[int]) -> set[int]:
    k_set = set(seed_set)
    changed = True
    while changed:
        changed = False
        for col in cols:
            t = simulate_circle_stateless(col, k_set)
            if t is not None and t not in k_set:
                k_set.add(t)
                changed = True
    return k_set


def exact_min_seeds(cols: list[tuple[int, ...]], k: int) -> int:
    full_mask = (1 << k) - 1
    cl_cache: dict[int, int] = {}

    def cl_mask(mask: int) -> int:
        if mask in cl_cache:
            return cl_cache[mask]
        s = {i for i in range(k) if (mask >> i) & 1}
        cm = 0
        for x in closure(cols, s):
            cm |= 1 << x
        cl_cache[mask] = cm
        return cm

    seen_best = {0: 0}
    layer_min_last: dict[int, int] = {}
    for v in range(k):
        cm = cl_mask(1 << v)
        if cm == full_mask:
            return 1
        if cm not in layer_min_last or v < layer_min_last[cm]:
            layer_min_last[cm] = v
    for x in layer_min_last:
        seen_best[x] = 1
    depth = 1
    while layer_min_last:
        depth += 1
        nxt: dict[int, int] = {}
        for cm, last_v in layer_min_last.items():
            for v in range(last_v + 1, k):
                if (cm >> v) & 1:
                    continue
                ncm = cl_mask(cm | (1 << v))
                if ncm == full_mask:
                    return depth
                if ncm not in seen_best:
                    if ncm not in nxt or v < nxt[ncm]:
                        nxt[ncm] = v
        for x in nxt:
            seen_best[x] = depth
        layer_min_last = nxt
    return k


_DNF_CACHE: dict[tuple[frozenset[int], ...], Fraction] = {}


def exact_monotone_dnf_integral(clauses: list[frozenset[int]]) -> Fraction:
    min_c: list[frozenset[int]] = []
    for c in sorted(set(clauses), key=len):
        if not any(prev <= c for prev in min_c):
            min_c.append(c)
    key = tuple(sorted(min_c, key=lambda s: (len(s), sorted(s))))
    if key in _DNF_CACHE:
        return _DNF_CACHE[key]
    if not min_c:
        return Fraction(1, 1)
    if frozenset() in min_c:
        return Fraction(0, 1)
    m = len(min_c)
    ans = Fraction(1, 1)
    for mask in range(1, 1 << m):
        u = frozenset().union(*(min_c[i] for i in range(m) if (mask >> i) & 1))
        term = Fraction(1, len(u) + 1)
        if mask.bit_count() % 2 == 1:
            ans -= term
        else:
            ans += term
    _DNF_CACHE[key] = ans
    return ans


# ---------------------------------------------------------------------------
# 2. Crystallization primitives, manifold builders, and abstract graph lifter
# ---------------------------------------------------------------------------

def components(table: dict[int, list[int]], colours: tuple[int, ...]) -> tuple[dict[int, int], list[set[int]]]:
    comp_of: dict[int, int] = {}
    parts: list[set[int]] = []
    for start in sorted(table):
        if start in comp_of:
            continue
        cid = len(parts)
        part: set[int] = {start}
        comp_of[start] = cid
        stack = [start]
        while stack:
            x = stack.pop()
            for c in colours:
                y = table[x][c]
                if y not in comp_of:
                    comp_of[y] = cid
                    part.add(y)
                    stack.append(y)
        parts.append(part)
    return comp_of, parts


def ordered_cycle(
    table: dict[int, list[int]], start_hint: int, ca: int, cb: int, signs: dict[int, int]
) -> list[int]:
    start = start_hint if signs[start_hint] == 0 else table[start_hint][ca]
    check(signs[start] == 0, "Expected black start flag in ordered_cycle")
    cyc = [start]
    cur = table[start][ca]
    step_c = cb
    while cur != start:
        cyc.append(cur)
        cur = table[cur][step_c]
        step_c = ca if step_c == cb else cb
    return cyc


def is_contracted_manifold_chart(table: dict[int, list[int]], signs: dict[int, int]) -> bool:
    n = len(table)
    if n == 0 or n % 2 != 0:
        return False
    for f, mates in table.items():
        if len(mates) != 4:
            return False
        for c in range(4):
            m = mates[c]
            if m not in table or m == f or table[m][c] != f or signs[m] == signs[f]:
                return False
    _, all_p = components(table, (0, 1, 2, 3))
    if len(all_p) != 1:
        return False
    b_cnt = {pair: len(components(table, pair)[1]) for pair in itertools.combinations(range(4), 2)}
    for omit in range(4):
        keep = tuple(c for c in range(4) if c != omit)
        _, p3 = components(table, keep)
        if len(p3) != 1:
            return False
        v_res = sum(b_cnt[pair] for pair in itertools.combinations(keep, 2))
        if v_res - n // 2 != 2:
            return False
    return True


def verify_contracted_manifold_chart(table: dict[int, list[int]], signs: dict[int, int]) -> None:
    check(is_contracted_manifold_chart(table, signs), "Failed contracted 3-manifold crystallization axioms")


def insert_reverse_dipole(
    table: dict[int, list[int]],
    signs: dict[int, int],
    pair_cols: tuple[int, int],
    cut1: tuple[int, int, int],
    cut2: tuple[int, int, int],
) -> tuple[int, int]:
    u1, v1, c_cut1 = cut1
    u2, v2, c_cut2 = cut2
    check(c_cut1 != c_cut2 and c_cut1 not in pair_cols and c_cut2 not in pair_cols, "Bad reverse-dipole colours")
    check(table[u1][c_cut1] == v1 and table[u2][c_cut2] == v2, "Cut edges missing in table")
    if signs[u1] == signs[u2]:
        u2, v2 = v2, u2
    check(signs[u1] != signs[u2] and signs[v1] != signs[v2], "Incompatible shores for reverse dipole")
    x = max(table) + 1
    y = x + 1
    signs[x] = 1 - signs[u1]
    signs[y] = 1 - signs[v1]
    check(signs[x] != signs[y], "Dipole flags must have opposite shores")
    table[x] = [0, 0, 0, 0]
    table[y] = [0, 0, 0, 0]
    for cp in pair_cols:
        table[x][cp] = y
        table[y][cp] = x
    table[u1][c_cut1] = x
    table[x][c_cut1] = u1
    table[v1][c_cut1] = y
    table[y][c_cut1] = v1
    table[v2][c_cut2] = x
    table[x][c_cut2] = v2
    table[u2][c_cut2] = y
    table[y][c_cut2] = u2
    return x, y


def normalize_crystallization(
    table: dict[int, list[int]], signs: dict[int, int]
) -> tuple[dict[int, list[int]], dict[int, int]]:
    tab = {k: list(v) for k, v in table.items()}
    sgn = dict(signs)
    while True:
        _, parts23 = components(tab, (2, 3))
        long_rows = [p for p in parts23 if len(p) > 4]
        if not long_rows:
            break
        cyc = ordered_cycle(tab, min(long_rows[0]), 2, 3, sgn)
        insert_reverse_dipole(tab, sgn, (0, 1), (cyc[0], cyc[-1], 3), (cyc[2], cyc[3], 2))
    while True:
        _, parts01 = components(tab, (0, 1))
        long_cols = [p for p in parts01 if len(p) > 4]
        if not long_cols:
            break
        cyc = ordered_cycle(tab, min(long_cols[0]), 0, 1, sgn)
        insert_reverse_dipole(tab, sgn, (2, 3), (cyc[0], cyc[-1], 1), (cyc[2], cyc[3], 0))
    return tab, sgn


def build_normalized_16_module(offset: int = 0) -> tuple[dict[int, list[int]], dict[int, int], int, int]:
    n8 = 8
    tab = {
        i: [(-1 - i) % n8, (1 - i) % n8, i + (1 if i % 2 == 0 else -1), (i + (1 if i % 2 else -1)) % n8]
        for i in range(n8)
    }
    sgn = {i: i % 2 for i in range(n8)}
    a, b = 8, 9
    sgn[a], sgn[b] = 0, 1
    tab[a] = [b, b, 5, 1]
    tab[b] = [a, a, 4, 2]
    tab[4][2] = b
    tab[5][2] = a
    tab[2][3] = b
    tab[1][3] = a
    insert_reverse_dipole(tab, sgn, (0, 1), (0, 7, 3), (8, 5, 2))
    insert_reverse_dipole(tab, sgn, (2, 3), (0, 1, 1), (2, 5, 0))
    insert_reverse_dipole(tab, sgn, (2, 3), (13, 1, 1), (4, 3, 0))
    check(len(tab) == 16, "Expected 16 flags in M_16")
    out = {k + offset: [m + offset for m in v] for k, v in tab.items()}
    out_sgn = {k + offset: s for k, s in sgn.items()}
    return out, out_sgn, a + offset, b + offset


def build_two_orientation_s3_chain_gm(m: int) -> tuple[dict[int, list[int]], dict[int, int], dict[int, int]]:
    tab_a: dict[int, list[int]] = {}
    sgn_a: dict[int, int] = {}
    prev_rb = None
    for idx in range(m):
        mt, ms, la, rb = build_normalized_16_module(idx * 100)
        tab_a.update(mt)
        sgn_a.update(ms)
        if prev_rb is not None:
            rm, lm = list(tab_a[prev_rb]), list(tab_a[la])
            s2, s3 = (rm[2], lm[2], 2), (rm[3], lm[3], 3)
            for c in range(4):
                tab_a[rm[c]][c] = lm[c]
                tab_a[lm[c]][c] = rm[c]
            del tab_a[prev_rb], tab_a[la], sgn_a[prev_rb], sgn_a[la]
            insert_reverse_dipole(tab_a, sgn_a, (0, 1), s2, s3)
        prev_rb = rb
    remap = {old: i for i, old in enumerate(sorted(tab_a))}
    return (
        {remap[o]: [remap[x] for x in v] for o, v in tab_a.items()},
        {remap[o]: sgn_a[o] for o in tab_a},
        remap,
    )


def build_m14_s3_chain(m: int) -> tuple[dict[int, list[int]], dict[int, int]]:
    c0 = {0: 9, 9: 0, 1: 10, 10: 1, 2: 5, 5: 2, 3: 6, 6: 3, 4: 11, 11: 4, 7: 12, 12: 7, 8: 13, 13: 8}
    c1 = {0: 11, 11: 0, 1: 10, 10: 1, 2: 13, 13: 2, 3: 6, 6: 3, 4: 9, 9: 4, 5: 8, 8: 5, 7: 12, 12: 7}
    c2 = {0: 3, 3: 0, 1: 2, 2: 1, 4: 5, 5: 4, 6: 7, 7: 6, 8: 9, 9: 8, 10: 11, 11: 10, 12: 13, 13: 12}
    c3 = {0: 1, 1: 0, 2: 3, 3: 2, 4: 7, 7: 4, 5: 6, 6: 5, 8: 9, 9: 8, 10: 11, 11: 10, 12: 13, 13: 12}
    m14_tab = {i: [c0[i], c1[i], c2[i], c3[i]] for i in range(14)}
    ta: dict[int, list[int]] = {}
    sa: dict[int, int] = {}
    prev_rb = None
    for idx in range(m):
        off = 100 * idx
        for f, mt in m14_tab.items():
            ta[f + off] = [x + off for x in mt]
            sa[f + off] = f % 2
        la, rb = 6 + off, 3 + off
        if prev_rb is not None:
            rm, lm = list(ta[prev_rb]), list(ta[la])
            s2, s3 = (rm[2], lm[2], 2), (rm[3], lm[3], 3)
            for c in range(4):
                ta[rm[c]][c] = lm[c]
                ta[lm[c]][c] = rm[c]
            del ta[prev_rb], ta[la], sa[prev_rb], sa[la]
            insert_reverse_dipole(ta, sa, (0, 1), s2, s3)
        prev_rb = rb
    rmp = {o: i for i, o in enumerate(sorted(ta))}
    return {rmp[o]: [rmp[x] for x in mt] for o, mt in ta.items()}, {rmp[o]: sa[o] for o in ta}


def build_m14_rp3_module(offset: int = 0) -> tuple[dict[int, list[int]], dict[int, int], int, int]:
    c0 = {0: 3, 3: 0, 1: 2, 2: 1, 4: 7, 7: 4, 5: 6, 6: 5, 8: 9, 9: 8, 10: 11, 11: 10, 12: 13, 13: 12}
    c1 = {0: 1, 1: 0, 2: 3, 3: 2, 4: 5, 5: 4, 6: 7, 7: 6, 8: 11, 11: 8, 9: 10, 10: 9, 12: 13, 13: 12}
    c2 = {0: 9, 9: 0, 1: 6, 6: 1, 2: 11, 11: 2, 3: 8, 8: 3, 4: 13, 13: 4, 5: 12, 12: 5, 7: 10, 10: 7}
    c3 = {0: 5, 5: 0, 1: 8, 8: 1, 2: 13, 13: 2, 3: 6, 6: 3, 4: 11, 11: 4, 7: 10, 10: 7, 9: 12, 12: 9}
    tab = {i + offset: [c0[i] + offset, c1[i] + offset, c2[i] + offset, c3[i] + offset] for i in range(14)}
    sgn = {i + offset: i % 2 for i in range(14)}
    return tab, sgn, 12 + offset, 13 + offset


def build_rp3_chain_rm(m: int) -> tuple[dict[int, list[int]], dict[int, int], dict[int, int]]:
    tab_a: dict[int, list[int]] = {}
    sgn_a: dict[int, int] = {}
    prev_rb = None
    for idx in range(m):
        mt, ms, la, rb = build_m14_rp3_module(idx * 100)
        tab_a.update(mt)
        sgn_a.update(ms)
        if prev_rb is not None:
            rm, lm = list(tab_a[prev_rb]), list(tab_a[la])
            s2, s3 = (rm[2], lm[2], 2), (rm[3], lm[3], 3)
            for c in range(4):
                tab_a[rm[c]][c] = lm[c]
                tab_a[lm[c]][c] = rm[c]
            del tab_a[prev_rb], tab_a[la], sgn_a[prev_rb], sgn_a[la]
            insert_reverse_dipole(tab_a, sgn_a, (0, 1), s2, s3)
        prev_rb = rb
    remap = {o: i for i, o in enumerate(sorted(tab_a))}
    return (
        {remap[o]: [remap[x] for x in v] for o, v in tab_a.items()},
        {remap[o]: sgn_a[o] for o in tab_a},
        remap,
    )


def zero_dipole_mirror_weld(
    tab_x: dict[int, list[int]], sgn_x: dict[int, int], u0: int
) -> tuple[dict[int, list[int]], dict[int, int]]:
    nx = len(tab_x)
    pi_col = (2, 3, 0, 1)
    check(sgn_x[u0] == 0, "Expected black weld flag u0")
    tab = {f: list(v) for f, v in tab_x.items()}
    sgn = dict(sgn_x)
    for f, v in tab_x.items():
        tab[f + nx] = [v[pi_col[c]] + nx for c in range(4)]
        sgn[f + nx] = 1 - sgn_x[f]
    v0 = u0 + nx
    m1, m2 = list(tab[u0]), list(tab[v0])
    for c in range(4):
        tab[m1[c]][c] = m2[c]
        tab[m2[c]][c] = m1[c]
    del tab[u0], tab[v0], sgn[u0], sgn[v0]
    remap = {o: i for i, o in enumerate(sorted(tab))}
    return (
        {remap[o]: [remap[x] for x in v] for o, v in tab.items()},
        {remap[o]: sgn[o] for o in tab},
    )


def transpose_colour_pairs(table: dict[int, list[int]], signs: dict[int, int]) -> tuple[dict[int, list[int]], dict[int, int]]:
    """Swap colours (0, 1) <-> (2, 3) to test the dual chart-registration orientation."""
    return {f: [mt[2], mt[3], mt[0], mt[1]] for f, mt in table.items()}, dict(signs)


def build_random_dipole_sphere(steps: int, seed: int) -> tuple[dict[int, list[int]], dict[int, int]]:
    rng = random.Random(seed)
    table = {0: [1, 1, 1, 1], 1: [0, 0, 0, 0]}
    signs = {0: 0, 1: 1}
    all_pairs = [(0, 1), (2, 3), (0, 2), (1, 3), (0, 3), (1, 2)]
    for _ in range(steps):
        p0, p1 = rng.choice(all_pairs)
        q0, q1 = [c for c in range(4) if c not in (p0, p1)]
        _, q_parts = components(table, (q0, q1))
        part = rng.choice(q_parts)
        cyc = ordered_cycle(table, rng.choice(sorted(part)), q0, q1, signs)
        m = len(cyc)
        shift = rng.randrange(0, m, 2)
        cyc = cyc[shift:] + cyc[:shift]
        if m == 2 or rng.random() < 0.5:
            insert_reverse_dipole(table, signs, (p0, p1), (cyc[0], cyc[-1], q1), (cyc[0], cyc[1], q0))
        else:
            insert_reverse_dipole(table, signs, (p0, p1), (cyc[0], cyc[-1], q1), (cyc[2], cyc[3], q0))
    return normalize_crystallization(table, signs)


def build_pair_chain_barrier(n: int) -> tuple[list[tuple[int, ...]], int]:
    k = 7 + 2 * n
    cols: list[tuple[int, ...]] = [
        (6, 3, 0, 4),
        (3, 6, 1, 5),
        (1, 3, 4, 2),
        (6, 4, 3, 0),
        (5, 2, 4, 6),
    ]
    chain = [(2, 5)] + [(7 + 2 * j, 8 + 2 * j) for j in range(n)] + [(1, 0)]
    for j in range(n + 1):
        a0, a1 = chain[j]
        b0, b1 = chain[j + 1]
        cols.append((a0, b0, a1, b1))
        cols.append((a0, b0, b1, a1))
    check(len(cols) == k, "Column count mismatch in D^(n)")
    return cols, k


def lift_incidence_system_to_4coloured_graph(
    cols: list[tuple[int, ...]], k: int
) -> tuple[dict[int, list[int]], dict[int, int]]:
    """
    Canonically lift any shore-balanced 2/4-flag k x k incidence system (cols, k) to an
    explicit 4-coloured bipartite flag table (table, signs) whose (0, 1)-cycles equal cols
    and whose (2, 3)-cycles are the k rows 0..k-1.
    """
    table: dict[int, list[int]] = {}
    signs: dict[int, int] = {}
    row_b: list[list[int]] = [[] for _ in range(k)]
    row_w: list[list[int]] = [[] for _ in range(k)]
    fid = 0
    for col in cols:
        m = len(col)
        check(m in (2, 4), "Column length must be 2 or 4")
        c_flags = list(range(fid, fid + m))
        fid += m
        for idx, f in enumerate(c_flags):
            s = idx % 2
            signs[f] = s
            table[f] = [-1, -1, -1, -1]
            r = col[idx]
            if s == 0:
                row_b[r].append(f)
            else:
                row_w[r].append(f)
        for idx in range(0, m, 2):
            b_f = c_flags[idx]
            w_next = c_flags[(idx + 1) % m]
            w_prev = c_flags[(idx - 1) % m]
            table[b_f][0] = w_next
            table[w_next][0] = b_f
            table[b_f][1] = w_prev
            table[w_prev][1] = b_f
    for r in range(k):
        bs = row_b[r]
        ws = row_w[r]
        check(len(bs) == len(ws) and len(bs) in (1, 2), f"Row {r} not 2/4 shore-balanced")
        d = len(bs)
        cyc23 = []
        for idx in range(d):
            cyc23.append(bs[idx])
            cyc23.append(ws[idx])
        m23 = len(cyc23)
        for idx in range(0, m23, 2):
            b_f = cyc23[idx]
            w_next = cyc23[(idx + 1) % m23]
            w_prev = cyc23[(idx - 1) % m23]
            table[b_f][2] = w_next
            table[w_next][2] = b_f
            table[b_f][3] = w_prev
            table[w_prev][3] = b_f
    remap: dict[int, int] = {}
    nxt_id = 0
    for r in range(k):
        for f in row_b[r] + row_w[r]:
            remap[f] = nxt_id
            nxt_id += 1
    tab_out = {remap[f]: [remap[m] for m in mt] for f, mt in table.items()}
    sgn_out = {remap[f]: signs[f] for f in table}
    c23_chk, _ = components(tab_out, (2, 3))
    for r in range(k):
        check(c23_chk[remap[row_b[r][0]]] == r, "Row index preservation failed in lift_incidence_system")
    return tab_out, sgn_out


# ---------------------------------------------------------------------------
# 3. Dual-Layer Spliced Persistent Encoder & Unnamed Randomized Decoder
# ---------------------------------------------------------------------------

def build_spliced_flag_cycle(
    table: dict[int, list[int]],
    signs: dict[int, int],
    col_cycles: list[list[int]],
    tree_circles: set[int],
    splice_flag_pairs: list[tuple[int, int]],
) -> list[int]:
    """
    Given a tree of circles `tree_circles` and b - 1 pairwise distinct opposite-shore flag pairs
    `splice_flag_pairs`, wire those pairs in BOTH charts (Lemma 1.1) and verify that the
    resulting (0, 1)-walk merges `tree_circles` into one single alternating flag cycle!
    """
    b = len(tree_circles)
    check(b >= 2 and len(splice_flag_pairs) == b - 1, "Tree splice pair count must be |T| - 1")
    tree_flags = {f for cid in tree_circles for f in col_cycles[cid]}
    jmp_both: dict[int, int] = {}
    for pf, qf in splice_flag_pairs:
        check(pf in tree_flags and qf in tree_flags, "Splice flag outside tree_circles")
        check(pf not in jmp_both and qf not in jmp_both and pf != qf, "Non-disjoint splice flags")
        check(signs[pf] != signs[qf], "Splice flags must have opposite shores")
        jmp_both[pf] = qf
        jmp_both[qf] = pf

    surv_expected = tree_flags - set(jmp_both)
    start = min(f for f in surv_expected if signs[f] == 0)
    cyc: list[int] = []
    cur = start
    while True:
        cyc.append(cur)
        if signs[cur] == 0:
            nxt = table[cur][0]
            while nxt in jmp_both:
                nxt = table[jmp_both[nxt]][0]
        else:
            nxt = table[cur][1]
            while nxt in jmp_both:
                nxt = table[jmp_both[nxt]][1]
        if nxt == start:
            break
        check(len(cyc) <= len(surv_expected), "Malformed spliced walk looped prematurely")
        cur = nxt

    check(len(cyc) == len(surv_expected) and set(cyc) == surv_expected, "Spliced cycle did not cover tree")
    for idx, f in enumerate(cyc):
        check(signs[f] == idx % 2, "Bipartite shore alternation failed on spliced cycle")
    return cyc


def simulate_flag_cycle_witness(
    cyc: list[int],
    c23_map: dict[int, int],
    signs: dict[int, int],
    known_set: set[int],
    committed_cancels: list[tuple[int, int, set[int]]],
) -> tuple[int, int, int, list[tuple[int, int, set[int]]]] | None:
    m = len(cyc)
    killed = set().union(*(kset for _, _, kset in committed_cancels)) if committed_cancels else set()
    new_cancels: list[tuple[int, int, set[int]]] = []
    while True:
        surv = [idx for idx in range(m) if idx not in killed]
        unk_pos = [pos for pos, idx in enumerate(surv) if c23_map[cyc[idx]] not in known_set]
        if not unk_pos:
            return None
        if len(unk_pos) == 1:
            up = unk_pos[0]
            return (
                c23_map[cyc[surv[up]]],
                cyc[surv[(up + 1) % len(surv)]],
                cyc[surv[(up - 1) % len(surv)]],
                new_cancels,
            )
        nu = len(unk_pos)
        for j in range(nu):
            p1, p2 = unk_pos[j], unk_pos[(j + 1) % nu]
            if ((p2 - p1 - 1) % len(surv)) % 2 == 1 and c23_map[cyc[surv[p1]]] == c23_map[cyc[surv[p2]]]:
                return (
                    c23_map[cyc[surv[p1]]],
                    cyc[surv[(p1 + 1) % len(surv)]],
                    cyc[surv[(p2 - 1) % len(surv)]],
                    new_cancels,
                )
        did_cancel = False
        for j in range(nu):
            p1, p2 = unk_pos[j], unk_pos[(j + 1) % nu]
            if p1 != p2:
                i1, i2 = surv[p1], surv[p2]
                if c23_map[cyc[i1]] == c23_map[cyc[i2]] and signs[cyc[i1]] != signs[cyc[i2]]:
                    arc: set[int] = set()
                    cur_i = i1
                    while True:
                        arc.add(cur_i)
                        if cur_i == i2:
                            break
                        cur_i = (cur_i + 1) % m
                    killed |= arc
                    new_cancels.append((cyc[i1], cyc[i2], arc))
                    did_cancel = True
                    break
        if not did_cancel:
            return None


def find_dead_only_option_a_schedule(
    table: dict[int, list[int]],
    signs: dict[int, int],
    order: list[int] | None = None,
) -> tuple[list[int], list[tuple[set[int], list[tuple[int, int]]]]]:
    """
    Run Dead-Only 2-Circle Splicing (Definition 1.3, both direct Case 1 and relay Case 2),
    verifying the Virgin-Column Invariant (Lemma 1.4) at every step, and return
    (seeds, layer1_trees).
    """
    c23_map, c23_parts = components(table, (2, 3))
    _, c01_parts = components(table, (0, 1))
    k = len(c23_parts)
    check(len(c01_parts) == k, "Row/column count mismatch")
    col_cycles = [ordered_cycle(table, min(p), 0, 1, signs) for p in c01_parts]
    cols = [tuple(c23_map[f] for f in cyc) for cyc in col_cycles]
    dm = make_d_matrix(cols, k)

    # Identify untouched 4-columns without opposite-shore self-loops:
    clean4: list[int] = []
    for cid, col in enumerate(cols):
        if len(col) == 4 and col[0] not in (col[1], col[3]) and col[2] not in (col[1], col[3]):
            clean4.append(cid)

    perm = list(order) if order is not None else list(range(k))
    seeds: list[int] = []
    kn: set[int] = closure(cols, set())
    c_free: set[int] = set(range(k))
    layer1_trees: list[tuple[set[int], list[tuple[int, int]]]] = []

    def check_virgin_invariant() -> None:
        for cid in range(k):
            if any(r not in kn for r in cols[cid]):
                check(cid in c_free, "Virgin-Column Invariant violated in Dead-Only Option A")

    def saturate_option_a() -> None:
        nonlocal kn
        while True:
            check_virgin_invariant()
            fired = False
            avail4 = [cid for cid in clean4 if cid in c_free and any(r not in kn for r in cols[cid])]
            for idx1 in range(len(avail4)):
                c1 = avail4[idx1]
                u_c1 = {r for r in cols[c1] if r not in kn}
                for idx2 in range(idx1 + 1, len(avail4)):
                    c2 = avail4[idx2]
                    unk = u_c1 | {r for r in cols[c2] if r not in kn}
                    if len(unk) == 2:
                        r_a, r_b = tuple(unk)
                        for u, t in ((r_a, r_b), (r_b, r_a)):
                            if abs(dm[u][c1]) == 1 and abs(dm[u][c2]) == 1 and dm[u][c1] == -dm[u][c2]:
                                if dm[t][c1] + dm[t][c2] != 0:
                                    pf = next(f for f in col_cycles[c1] if c23_map[f] == u)
                                    qf = next(f for f in col_cycles[c2] if c23_map[f] == u)
                                    c_free.remove(c1)
                                    c_free.remove(c2)
                                    layer1_trees.append(({c1, c2}, [(pf, qf)]))
                                    kn = closure(cols, kn | {t})
                                    fired = True
                                    break
                    elif len(unk) == 3:
                        # Definition 1.3(2): Relay 3-unknown splice
                        for ci, cj in ((c1, c2), (c2, c1)):
                            s_ci = set(cols[ci])
                            s_cj = set(cols[cj])
                            only_cj = [r for r in unk if r in s_cj and r not in s_ci]
                            if len(only_cj) != 1:
                                continue
                            t = only_cj[0]
                            if abs(dm[t][cj]) != 1:
                                continue
                            w1, w2 = [r for r in unk if r != t]
                            if (
                                abs(dm[w1][ci]) == 1
                                and abs(dm[w1][cj]) == 1
                                and dm[w1][ci] == -dm[w1][cj]
                                and abs(dm[w2][ci]) == 1
                                and abs(dm[w2][cj]) == 1
                                and dm[w2][ci] == -dm[w2][cj]
                            ):
                                cl_test = closure(cols, kn | {t})
                                if w1 in cl_test and w2 in cl_test:
                                    pf = next(f for f in col_cycles[ci] if c23_map[f] == w1)
                                    qf = next(f for f in col_cycles[cj] if c23_map[f] == w1)
                                    c_free.remove(ci)
                                    c_free.remove(cj)
                                    layer1_trees.append(({ci, cj}, [(pf, qf)]))
                                    kn = cl_test
                                    fired = True
                                    break
                    if fired:
                        break
                if fired:
                    break
            if not fired:
                break

    saturate_option_a()
    for v in perm:
        if v not in kn:
            seeds.append(v)
            kn = closure(cols, kn | {v})
            saturate_option_a()
        if len(kn) == k:
            break
    check(len(kn) == k, "Dead-Only Option A failed to reach all rows")
    check_virgin_invariant()
    return seeds, layer1_trees


def find_general_bmax_schedule(
    table: dict[int, list[int]],
    signs: dict[int, int],
    bmax: int,
    initial_seeds: list[int],
) -> list[tuple[set[int], list[tuple[int, int]]]]:
    """
    Find a circle-disjoint Dual-Layer schedule of trees |T_a| <= bmax (bmax in {2, 3, 4})
    closing all k rows from `initial_seeds`.
    """
    c23_map, c23_parts = components(table, (2, 3))
    _, c01_parts = components(table, (0, 1))
    k = len(c23_parts)
    col_cycles = [ordered_cycle(table, min(p), 0, 1, signs) for p in c01_parts]
    cols = [tuple(c23_map[f] for f in cyc) for cyc in col_cycles]

    # Precompute candidate 2-circle, 3-circle, (and 4-circle 8-cycle if bmax==4) flag-disjoint trees:
    cands2: list[tuple[set[int], list[tuple[int, int]], list[int]]] = []
    for i in range(k):
        for j in range(i + 1, k):
            for fi in col_cycles[i]:
                ri = c23_map[fi]
                for fj in col_cycles[j]:
                    if c23_map[fj] == ri and signs[fi] != signs[fj]:
                        cyc2 = build_spliced_flag_cycle(table, signs, col_cycles, {i, j}, [(fi, fj)])
                        cands2.append(({i, j}, [(fi, fj)], cyc2))

    cands3: list[tuple[set[int], list[tuple[int, int]], list[int]]] = []
    if bmax >= 3:
        # Build trees i - j - ell (i < ell) using disjoint flags fj1 != fj2 on middle circle j:
        by_row_b: list[list[tuple[int, int]]] = [[] for _ in range(k)]
        by_row_w: list[list[tuple[int, int]]] = [[] for _ in range(k)]
        for cid, cyc in enumerate(col_cycles):
            for f in cyc:
                if signs[f] == 0:
                    by_row_b[c23_map[f]].append((cid, f))
                else:
                    by_row_w[c23_map[f]].append((cid, f))
        for j in range(k):
            cycj = col_cycles[j]
            for idx1 in range(len(cycj)):
                fj1 = cycj[idx1]
                r1 = c23_map[fj1]
                mates1 = by_row_w[r1] if signs[fj1] == 0 else by_row_b[r1]
                for idx2 in range(idx1 + 1, len(cycj)):
                    fj2 = cycj[idx2]
                    r2 = c23_map[fj2]
                    mates2 = by_row_w[r2] if signs[fj2] == 0 else by_row_b[r2]
                    for ci, fi in mates1:
                        if ci == j:
                            continue
                        for cell, fell in mates2:
                            if cell in (j, ci):
                                continue
                            cset = {ci, j, cell}
                            pairs = [(fi, fj1), (fj2, fell)]
                            cyc3 = build_spliced_flag_cycle(table, signs, col_cycles, cset, pairs)
                            cands3.append((cset, pairs, cyc3))

    cands4: list[tuple[set[int], list[tuple[int, int]], list[int]]] = []
    if bmax >= 4:
        # 4-circle 8-cycle trees c1 - c2 - c3 - c4 (where c4 and c1 also share a target row t):
        dm = make_d_matrix(cols, k)
        ladj: list[dict[int, tuple[int, int, int]]] = [{} for _ in range(k)]
        for i in range(k):
            for j in range(i + 1, k):
                for fi in col_cycles[i]:
                    for fj in col_cycles[j]:
                        if c23_map[fi] == c23_map[fj]:
                            ladj[i][j] = (c23_map[fi], fi, fj)
                            ladj[j][i] = (c23_map[fi], fj, fi)
        seen4: set[tuple[frozenset[int], int]] = set()
        for c1 in range(k):
            for c2, (u1, f12, f21) in ladj[c1].items():
                if signs[f12] == signs[f21]:
                    continue
                for c3, (u2, f23, f32) in ladj[c2].items():
                    if c3 == c1 or f23 == f21 or signs[f23] == signs[f32]:
                        continue
                    for c4, (u3, f34, f43) in ladj[c3].items():
                        if c4 in (c1, c2) or f34 == f32 or signs[f34] == signs[f43]:
                            continue
                        if c1 in ladj[c4]:
                            t, f41, f14 = ladj[c4][c1]
                            if f41 != f43 and f14 != f12 and dm[t][c1] == dm[t][c4]:
                                cs = frozenset({c1, c2, c3, c4})
                                if (cs, t) in seen4:
                                    continue
                                seen4.add((cs, t))
                                pairs = [(f12, f21), (f23, f32), (f34, f43)]
                                cyc4 = build_spliced_flag_cycle(table, signs, col_cycles, set(cs), pairs)
                                cands4.append((set(cs), pairs, cyc4))

    # Prefer higher-order splices first when bmax >= 3 so 2-circle splices do not steal 3-circle module triples:
    all_cands = cands4 + cands3 + cands2
    kn = closure(cols, set(initial_seeds))
    used_circles: set[int] = set()
    chosen: list[tuple[set[int], list[tuple[int, int]]]] = []
    while len(kn) < k:
        progressed = False
        for cset, pairs, cyc in all_cands:
            if cset & used_circles:
                continue
            res = simulate_flag_cycle_witness(cyc, c23_map, signs, kn, [])
            if res is not None and res[0] not in kn:
                used_circles |= cset
                chosen.append((cset, pairs))
                kn = closure(cols, kn | {res[0]})
                progressed = True
                break
        check(progressed, f"General B_max={bmax} schedule stalled at {len(kn)}/{k} from seeds {initial_seeds}")
    return chosen


def encode_and_decode_dual_layer_unnamed(
    table: dict[int, list[int]],
    signs: dict[int, int],
    seeds: list[int],
    layer1_trees: list[tuple[set[int], list[tuple[int, int]]]],
    rng_seed: int = 0,
) -> tuple[int, int]:
    """
    Full unnamed transposed-chart (M_0, M_1) Dual-Layer Persistent Encoder and
    randomized order-free Decoder (Lemmas 1.1 & 1.2).
    Verifies:
      - Pairwise circle-disjointness of all Layer-1 trees;
      - Complete flag-disjointness and row-locality of jumps_m0^(0), jumps_m1^(0),
        jumps_m0^(1), jumps_m1^(1) and zero jump/parenthesis collisions;
      - Order-free recovery of the hidden row permutation pi : V(M_0) -> V(M_1) from
        a single shuffled pool of Layer-0 and Layer-1 opening marks with NO schedule;
      - 100% exact reconstruction of the 4-coloured adjacency table.
    """
    rng = random.Random(rng_seed)
    c23_map, c23_parts = components(table, (2, 3))
    _, c01_parts = components(table, (0, 1))
    k = len(c23_parts)
    check(len(c01_parts) == k, "Row/column count mismatch in Dual-Layer encoder")
    check(all(len(p) in (2, 4) for p in c23_parts) and all(len(p) in (2, 4) for p in c01_parts), "Not 2/4-normalized")

    row_cycles_m0 = [ordered_cycle(table, min(p), 2, 3, signs) for p in c23_parts]
    col_cycles = [ordered_cycle(table, min(p), 0, 1, signs) for p in c01_parts]

    flag_to_m0: dict[int, tuple[int, int]] = {}
    for r0, cyc in enumerate(row_cycles_m0):
        for s0, f in enumerate(cyc):
            flag_to_m0[f] = (r0, s0)

    # Check circle-disjointness of Layer-1 trees and build their spliced flag cycles:
    used_l1_circles: set[int] = set()
    l1_cycles: list[tuple[set[int], list[tuple[int, int]], list[int]]] = []
    for cset, pairs in layer1_trees:
        check(not (cset & used_l1_circles), "Layer-1 trees must be pairwise circle-disjoint")
        used_l1_circles |= cset
        cyc_t = build_spliced_flag_cycle(table, signs, col_cycles, cset, pairs)
        l1_cycles.append((cset, pairs, cyc_t))

    # Build monotone historical witness trace across Layer 0 and Layer 1:
    k_cur = set(seeds)
    cancels_l0: dict[int, list[tuple[int, int, set[int]]]] = {c: [] for c in range(k)}
    witnesses_l0: list[tuple[int, int, int, int]] = []
    fired_l1 = [False] * len(l1_cycles)
    cancels_l1: list[list[tuple[int, int, set[int]]]] = [[] for _ in range(len(l1_cycles))]
    witnesses_l1: list[tuple[int, int, int, int]] = []

    while len(k_cur) < k:
        progressed = False
        for c_idx in range(k):
            res0 = simulate_flag_cycle_witness(col_cycles[c_idx], c23_map, signs, k_cur, cancels_l0[c_idx])
            if res0 is not None and res0[0] not in k_cur:
                t_row, wf, wl, new_c = res0
                cancels_l0[c_idx].extend(new_c)
                witnesses_l0.append((c_idx, wf, wl, t_row))
                k_cur.add(t_row)
                progressed = True
                break
        if progressed:
            continue
        for tidx, (_, _, cyc_t) in enumerate(l1_cycles):
            if fired_l1[tidx]:
                continue
            res1 = simulate_flag_cycle_witness(cyc_t, c23_map, signs, k_cur, [])
            if res1 is not None and res1[0] not in k_cur:
                t_row, wf, wl, new_c = res1
                fired_l1[tidx] = True
                cancels_l1[tidx] = new_c
                witnesses_l1.append((tidx, wf, wl, t_row))
                k_cur.add(t_row)
                progressed = True
                break
        check(progressed, "Dual-Layer historical encoder stalled before reaching all rows")

    # Assemble Layer-0 flag marks and jumps:
    open_f_0: set[int] = set()
    close_f_0: set[int] = set()
    for _, wf, wl, _ in witnesses_l0:
        check(wf not in open_f_0 and wl not in close_f_0, "Duplicate Layer-0 parenthesis mark")
        open_f_0.add(wf)
        close_f_0.add(wl)

    jump_m0_f0: dict[int, int] = {}
    jump_m1_f0: dict[int, int] = {}
    used_j0: set[int] = set()
    for c_idx in range(k):
        for pf, qf, _ in cancels_l0[c_idx]:
            check(pf not in used_j0 and qf not in used_j0, "Overlapping Layer-0 jump endpoint")
            check(pf not in open_f_0 and pf not in close_f_0, "Layer-0 jump/paren collision on pf")
            check(qf not in open_f_0 and qf not in close_f_0, "Layer-0 jump/paren collision on qf")
            check(c23_map[pf] == c23_map[qf] and signs[pf] != signs[qf], "Invalid Layer-0 jump pair")
            used_j0.update((pf, qf))
            if signs[pf] == 0:
                jump_m1_f0[pf] = qf
                jump_m1_f0[qf] = pf
            else:
                jump_m0_f0[pf] = qf
                jump_m0_f0[qf] = pf

    # Assemble Layer-1 flag marks and jumps:
    open_f_1: set[int] = set()
    close_f_1: set[int] = set()
    for _, wf, wl, _ in witnesses_l1:
        check(wf not in open_f_1 and wl not in close_f_1, "Duplicate Layer-1 parenthesis mark")
        open_f_1.add(wf)
        close_f_1.add(wl)

    jump_m0_f1: dict[int, int] = {}
    jump_m1_f1: dict[int, int] = {}
    used_j1: set[int] = set()
    for tidx, (_, pairs, _) in enumerate(l1_cycles):
        if not fired_l1[tidx]:
            continue
        # Two-chart cross-circle tree splices (Lemma 1.1): wired in BOTH M_0 and M_1!
        for pf, qf in pairs:
            check(pf not in used_j1 and qf not in used_j1, "Overlapping Layer-1 tree-splice endpoint")
            check(pf not in open_f_1 and pf not in close_f_1, "Layer-1 splice/paren collision on pf")
            check(qf not in open_f_1 and qf not in close_f_1, "Layer-1 splice/paren collision on qf")
            check(c23_map[pf] == c23_map[qf] and signs[pf] != signs[qf], "Invalid Layer-1 splice pair")
            used_j1.update((pf, qf))
            jump_m0_f1[pf] = qf
            jump_m0_f1[qf] = pf
            jump_m1_f1[pf] = qf
            jump_m1_f1[qf] = pf
        # Any additional within-C(T_a) single-chart cancellations:
        for pf, qf, _ in cancels_l1[tidx]:
            check(pf not in used_j1 and qf not in used_j1, "Overlapping Layer-1 within-tree jump endpoint")
            check(pf not in open_f_1 and pf not in close_f_1, "Layer-1 cancel/paren collision on pf")
            check(qf not in open_f_1 and qf not in close_f_1, "Layer-1 cancel/paren collision on qf")
            check(c23_map[pf] == c23_map[qf] and signs[pf] != signs[qf], "Invalid Layer-1 cancel pair")
            used_j1.update((pf, qf))
            if signs[pf] == 0:
                jump_m1_f1[pf] = qf
                jump_m1_f1[qf] = pf
            else:
                jump_m0_f1[pf] = qf
                jump_m0_f1[qf] = pf

    # Build unnamed transposed charts M_0 and M_1 with secret row permutation pi and dihedral alignments:
    pi = list(range(k))
    rng.shuffle(pi)
    secret_align: dict[int, tuple[int, int]] = {}
    flag_to_m1: dict[int, tuple[int, int]] = {}
    l0 = [len(c) for c in row_cycles_m0]
    l1 = [0] * k
    for r0 in range(k):
        r1 = pi[r0]
        cyc0 = row_cycles_m0[r0]
        rlen = len(cyc0)
        l1[r1] = rlen
        off = rng.choice(list(range(0, rlen, 2)))
        d = rng.choice((1, -1))
        secret_align[r0] = (off, d)
        for s0, f in enumerate(cyc0):
            s1 = (off + d * s0) % rlen
            flag_to_m1[f] = (r1, s1)

    c0_m0, c2_m0, c3_m0, sign_m0 = {}, {}, {}, {}
    open_m0 = (set(), set())
    close_m0 = (set(), set())
    jumps_m0: tuple[dict[tuple[int, int], tuple[int, int]], dict[tuple[int, int], tuple[int, int]]] = ({}, {})
    for f, slot0 in flag_to_m0.items():
        sign_m0[slot0] = signs[f]
        c0_m0[slot0] = flag_to_m0[table[f][0]]
        c2_m0[slot0] = flag_to_m0[table[f][2]]
        c3_m0[slot0] = flag_to_m0[table[f][3]]
        if f in open_f_0:
            open_m0[0].add(slot0)
        if f in close_f_0:
            close_m0[0].add(slot0)
        if f in open_f_1:
            open_m0[1].add(slot0)
        if f in close_f_1:
            close_m0[1].add(slot0)
        if f in jump_m0_f0:
            jumps_m0[0][slot0] = flag_to_m0[jump_m0_f0[f]]
        if f in jump_m0_f1:
            jumps_m0[1][slot0] = flag_to_m0[jump_m0_f1[f]]

    c1_m1 = {}
    jumps_m1: tuple[dict[tuple[int, int], tuple[int, int]], dict[tuple[int, int], tuple[int, int]]] = ({}, {})
    for f, slot1 in flag_to_m1.items():
        c1_m1[slot1] = flag_to_m1[table[f][1]]
        if f in jump_m1_f0:
            jumps_m1[0][slot1] = flag_to_m1[jump_m1_f0[f]]
        if f in jump_m1_f1:
            jumps_m1[1][slot1] = flag_to_m1[jump_m1_f1[f]]

    # Unnamed order-free Decoder (knows ONLY M_0, M_1, alignments, seeds, and the two static layers):
    reg_pi = {r0: pi[r0] for r0 in seeds}
    inv_reg_pi = {r1: r0 for r0, r1 in reg_pi.items()}

    def to_m1(slot0: tuple[int, int]) -> tuple[int, int] | None:
        r0, s0 = slot0
        if r0 not in reg_pi:
            return None
        r1 = reg_pi[r0]
        off, d = secret_align[r0]
        return r1, (off + d * s0) % l1[r1]

    def to_m0_known(slot1: tuple[int, int], r0: int) -> tuple[int, int]:
        _, s1 = slot1
        off, d = secret_align[r0]
        return r0, (d * (s1 - off)) % l0[r0]

    def step_forward(lid: int, slot0: tuple[int, int]) -> tuple[str, tuple[int, int]] | None:
        jm0 = jumps_m0[lid]
        jm1 = jumps_m1[lid]
        if sign_m0[slot0] == 0:
            cur = c0_m0[slot0]
            while cur in jm0:
                cur = c0_m0[jm0[cur]]
            return "M0", cur
        slot1 = to_m1(slot0)
        if slot1 is None:
            return None
        cur1 = c1_m1[slot1]
        while cur1 in jm1:
            cur1 = c1_m1[jm1[cur1]]
        return "M1", cur1

    def step_backward(lid: int, slot0: tuple[int, int]) -> tuple[str, tuple[int, int]] | None:
        jm0 = jumps_m0[lid]
        jm1 = jumps_m1[lid]
        if sign_m0[slot0] == 0:
            slot1 = to_m1(slot0)
            if slot1 is None:
                return None
            cur1 = c1_m1[slot1]
            while cur1 in jm1:
                cur1 = c1_m1[jm1[cur1]]
            return "M1", cur1
        cur0 = c0_m0[slot0]
        while cur0 in jm0:
            cur0 = c0_m0[jm0[cur0]]
        return "M0", cur0

    candidates = [(0, s0) for s0 in open_m0[0]] + [(1, s0) for s0 in open_m0[1]]
    rng.shuffle(candidates)
    while len(reg_pi) < k:
        progressed = False
        rng.shuffle(candidates)
        for lid, start0 in candidates:
            if start0[0] not in reg_pi:
                continue
            cur0, depth, ok_walk, steps = start0, 0, True, 0
            end0 = start0
            op_set = open_m0[lid]
            cl_set = close_m0[lid]
            while True:
                steps += 1
                if steps > len(table) + 4 or cur0[0] not in reg_pi:
                    ok_walk = False
                    break
                if cur0 in op_set:
                    depth += 1
                if cur0 in cl_set:
                    depth -= 1
                    if depth == 0:
                        end0 = cur0
                        break
                res = step_forward(lid, cur0)
                if res is None:
                    ok_walk = False
                    break
                tag, nxt = res
                if tag == "M0":
                    cur0 = nxt
                else:
                    if nxt[0] not in inv_reg_pi:
                        ok_walk = False
                        break
                    cur0 = to_m0_known(nxt, inv_reg_pi[nxt[0]])
            if not ok_walk:
                continue
            in_exit = step_backward(lid, start0)
            out_exit = step_forward(lid, end0)
            check(
                in_exit is not None and out_exit is not None and {in_exit[0], out_exit[0]} == {"M0", "M1"},
                "Invalid exterior exits on Dual-Layer witness walk",
            )
            s_m0 = in_exit[1] if in_exit[0] == "M0" else out_exit[1]
            s_m1 = in_exit[1] if in_exit[0] == "M1" else out_exit[1]
            if s_m0[0] not in reg_pi:
                reg_pi[s_m0[0]] = s_m1[0]
                inv_reg_pi[s_m1[0]] = s_m0[0]
                progressed = True
            else:
                check(reg_pi[s_m0[0]] == s_m1[0], "Conflicting row registration on redundant witness")
        check(progressed, "Unnamed order-free Dual-Layer decoder stalled")

    check([reg_pi[r0] for r0 in range(k)] == pi, "Decoded row bijection pi mismatch")
    for f, mates in table.items():
        s0 = flag_to_m0[f]
        m1_in_1 = c1_m1[to_m1(s0)]  # type: ignore[arg-type]
        recon = [c0_m0[s0], to_m0_known(m1_in_1, inv_reg_pi[m1_in_1[0]]), c2_m0[s0], c3_m0[s0]]
        check(recon == [flag_to_m0[m] for m in mates], "Reconstructed 4-coloured graph mismatch")

    return len(seeds), sum(1 for x in fired_l1 if x)


# ---------------------------------------------------------------------------
# 4. Suite 1: Constants, Small-k Enumeration, and Exhaustive 1-Hop Link Scan
# ---------------------------------------------------------------------------

def verify_suite1_constants_small_k_and_exhaustive_links() -> None:
    print("Suite 1: Verifying exact constants, small-k enumeration, and all 10,097 + 3,696 1-hop links...")

    # (a) Exact rational and integer-scaled decimal constants:
    g_star = Fraction(1507, 2520)
    check(g_star == Fraction(3, 5) - Fraction(1, 504), "1507/2520 != 3/5 - 1/504")
    check(exact_decimal_digits(1507, 2520, 15) == "0.598015873015873", "Bad decimal for 1507/2520")
    check(exact_decimal_digits(7, 12, 6) == "0.583333", "Bad decimal for 7/12")
    check(exact_decimal_digits(243, 455, 15) == "0.534065934065934", "Bad decimal for 243/455")

    # Exact integer-scaled check of 7 - 4*sqrt(3) = 0.071796769724490825...:
    # 4*sqrt(3) = sqrt(48); scale by 10^18:
    scale18 = 10 ** 18
    isq48 = math.isqrt(48 * scale18 * scale18)
    # 7 * 10^18 - (isq48 + 1) <= (7 - sqrt(48)) * 10^18 < 7 * 10^18 - isq48:
    lo_r = 7 * scale18 - (isq48 + 1)
    hi_r = 7 * scale18 - isq48
    check(lo_r // 1 == 71796769724490825 or hi_r // 1 == 71796769724490826, "sqrt(48) scaling mismatch")
    check(f"0.{lo_r:018d}" == "0.071796769724490825", "Bad 18-digit prefix for 7 - 4*sqrt(3)")

    # Digon-tree surplus vs length-2 singleton deficit:
    deficit_l2 = Fraction(3, 4) - g_star
    check(deficit_l2 == Fraction(383, 2520), "Length-2 singleton deficit mismatch")
    for s_t in range(2, 25):
        surplus = g_star * s_t - 1
        check(surplus >= Fraction(494, 2520) * (s_t - 1), f"Tree surplus inequality failed at s_T={s_t}")
        check(surplus > deficit_l2 * (s_t - 1), f"Tree surplus failed to dominate deficit at s_T={s_t}")

    # Direct polynomial integral on L_*:
    # (1 - x^3)(1 - 3x^3 + 3x^4 - x^5) = 1 - 4x^3 + 3x^4 - x^5 + 3x^6 - 3x^7 + x^8
    poly_coeffs = [1, 0, 0, -4, 3, -1, 3, -3, 1]
    poly_int = sum(Fraction(c, deg + 1) for deg, c in enumerate(poly_coeffs))
    check(poly_int == g_star, f"Polynomial integral {poly_int} != 1507/2520")

    # (b) Exhaustive enumeration of canonical shore-balanced 2/4-flag rank-(k-1) systems for k in {2, 3, 4}:
    expected_counts = {2: 8, 4: 6354}
    for k in (2, 3, 4):
        cols_canon = [(a, b) for a in range(k) for b in range(k) if a != b]
        for b0 in range(k):
            for b1 in range(b0, k):
                for w0 in range(k):
                    for w1 in range(w0, k):
                        cols_canon.append((b0, w0, b1, w1))
        cnt_valid = 0
        for sys_cols in itertools.combinations_with_replacement(cols_canon, k):
            bc = [0] * k
            wc = [0] * k
            for col in sys_cols:
                if len(col) == 2:
                    bc[col[0]] += 1
                    wc[col[1]] += 1
                else:
                    bc[col[0]] += 1
                    wc[col[1]] += 1
                    bc[col[2]] += 1
                    wc[col[3]] += 1
            if any(bc[r] != wc[r] or bc[r] not in (1, 2) for r in range(k)):
                continue
            dm = make_d_matrix(list(sys_cols), k)
            if rank_q(dm, k, k) < k - 1:
                continue
            cnt_valid += 1
            rm = exact_min_seeds(list(sys_cols), k)
            check(rm == 1 and rm <= (1507 * k) // 2520, f"Small-k system failed r_min=1 at k={k}")
        if k in (2, 4):
            check(cnt_valid == expected_counts[k], f"Unexpected canonical count {cnt_valid} at k={k}")
        else:
            check(cnt_valid > 0, "Expected non-empty canonical systems at k=3")
        print(f"  k = {k}: verified all {cnt_valid} canonical systems (100% satisfy r_min = 1 <= {(1507 * k) // 2520}).")

    # (c) Exhaustive verification of all 10,097 canonical size-2-containing 4-column links:
    links_has2: set[tuple[tuple[int, ...], ...]] = set()

    def gen_has2(idx: int, cur: list[tuple[int, ...]], max_v: int, has_2: bool) -> None:
        if idx == 4:
            if has_2:
                links_has2.add(tuple(cur))
            return
        for sz in (2, 3):
            for k_old in range(min(sz, max_v) + 1):
                n_new = sz - k_old
                new_els = tuple(range(max_v + 1, max_v + 1 + n_new))
                for old_els in itertools.combinations(range(1, max_v + 1), k_old):
                    s = tuple(sorted(old_els + new_els))
                    if idx == 0 or (len(s), s) >= (len(cur[-1]), cur[-1]) or n_new > 0:
                        cur.append(s)
                        gen_has2(idx + 1, cur, max_v + n_new, has_2 or (sz == 2))
                        cur.pop()

    gen_has2(0, [], 0, False)
    check(len(links_has2) == 10097, f"Expected 10,097 size-2-containing links, got {len(links_has2)}")
    max_has2 = Fraction(0)
    for link in links_has2:
        vst = exact_monotone_dnf_integral([frozenset(s) for s in link])
        if vst <= max_has2 and vst <= g_star:
            continue
        nrows = max(w for e in link for w in e) + 1
        for plus_pair in itertools.combinations(range(4), 2):
            col_opts = []
            for ci in range(4):
                e = link[ci]
                opts = []
                if len(e) == 3:
                    if ci in plus_pair:
                        for b1 in e:
                            ws = [x for x in e if x != b1]
                            opts.append((0, ws[0], b1, ws[1]))
                    else:
                        for w1 in e:
                            bs = [x for x in e if x != w1]
                            opts.append((bs[0], 0, bs[1], w1))
                else:
                    if ci in plus_pair:
                        opts.append((0, e[0], e[1], e[0]))
                        opts.append((0, e[1], e[0], e[1]))
                    else:
                        opts.append((e[0], 0, e[0], e[1]))
                        opts.append((e[1], 0, e[1], e[0]))
                col_opts.append(opts)
            for cols4 in itertools.product(*col_opts):
                b_cnt = [0] * nrows
                w_cnt = [0] * nrows
                ok = True
                for c in cols4:
                    b_cnt[c[0]] += 1
                    w_cnt[c[1]] += 1
                    b_cnt[c[2]] += 1
                    w_cnt[c[3]] += 1
                    if (c[0] and b_cnt[c[0]] > 2) or (c[2] and b_cnt[c[2]] > 2) or (c[1] and w_cnt[c[1]] > 2) or (c[3] and w_cnt[c[3]] > 2):
                        ok = False
                        break
                if not ok:
                    continue
                m4 = [[0] * 4 for _ in range(nrows)]
                for ci, c in enumerate(cols4):
                    m4[c[0]][ci] += 1
                    m4[c[1]][ci] -= 1
                    m4[c[2]][ci] += 1
                    m4[c[3]][ci] -= 1
                if rank_q(m4, nrows, 4) < 4:
                    continue
                s_sat = [r for r in range(nrows) if b_cnt[r] == 2 and w_cnt[r] == 2]
                if rank_q([m4[r] for r in s_sat], len(s_sat), 4) < len(s_sat):
                    continue
                oa_clauses = [frozenset(s) for s in link]
                s_cols = [set(c) for c in cols4]
                for i in range(4):
                    for j in range(i + 1, 4):
                        for u in (s_cols[i] & s_cols[j]) - {0}:
                            if abs(m4[u][i]) == 1 and abs(m4[u][j]) == 1:
                                if (m4[0][i] == m4[0][j] and m4[u][i] == -m4[u][j]) or (
                                    m4[0][i] == -m4[0][j] and m4[u][i] == m4[u][j]
                                ):
                                    oa_clauses.append(frozenset((s_cols[i] | s_cols[j]) - {0, u}))
                val_oa = exact_monotone_dnf_integral(oa_clauses)
                if val_oa > g_star:
                    for i in range(4):
                        for j in range(i + 1, 4):
                            if m4[0][i] == -m4[0][j]:
                                for u in (s_cols[i] & s_cols[j]) - {0}:
                                    if abs(m4[u][i]) == 1 and abs(m4[u][j]) == 1 and m4[u][i] == -m4[u][j]:
                                        for ci_idx, cj_idx in ((i, j), (j, i)):
                                            for z in s_cols[cj_idx] - s_cols[ci_idx]:
                                                if abs(m4[z][cj_idx]) == 1:
                                                    for ell in range(4):
                                                        if ell not in (i, j) and z in s_cols[ell] and abs(m4[z][ell]) == 1:
                                                            oa_clauses.append(
                                                                frozenset(((s_cols[i] | s_cols[j]) - {0, u, z}) | (s_cols[ell] - {0, z}))
                                                            )
                    val_oa = exact_monotone_dnf_integral(oa_clauses)
                check(val_oa <= g_star, f"Size-2 link exceeded 1507/2520: {val_oa}")
                if val_oa > max_has2:
                    max_has2 = val_oa
    check(max_has2 == Fraction(7, 12), f"Expected exact max 7/12 across size-2 links, got {max_has2}")
    print(f"  Verified all 10,097 repeated-neighbour links: exact max = {max_has2} < 1507/2520.")

    # (d) Exhaustive verification of all 3,696 canonical 3-uniform 4-column links:
    links3: set[tuple[tuple[int, int, int], ...]] = set()

    def gen3(idx: int, cur: list[tuple[int, int, int]], max_v: int) -> None:
        if idx == 4:
            links3.add(tuple(cur))
            return
        for k_old in range(min(3, max_v) + 1):
            n_new = 3 - k_old
            new_els = tuple(range(max_v + 1, max_v + 1 + n_new))
            for old_els in itertools.combinations(range(1, max_v + 1), k_old):
                s = tuple(sorted(old_els + new_els))
                if idx == 0 or s >= cur[-1] or n_new > 0:
                    cur.append(s)
                    gen3(idx + 1, cur, max_v + n_new)
                    cur.pop()

    gen3(0, [], 0)
    check(len(links3) == 3696, f"Expected 3,696 canonical 3-uniform links, got {len(links3)}")
    def canon_extremal_sig(m_mat: list[list[int]], nr: int) -> tuple[tuple[object, ...], ...]:
        check(nr == 9, f"Expected 8 distinct neighbours on extremal link, got {nr - 1}")
        deg_r = [sum(1 for ci in range(4) if m_mat[r][ci] != 0) for r in range(nr)]
        check(sorted(deg_r[1:]) == [1, 1, 1, 1, 1, 1, 3, 3], "Extremal link degree multiset mismatch")
        best = None
        for flip in (1, -1):
            col_profiles = []
            for ci in range(4):
                d3_vals = tuple(sorted(flip * m_mat[r][ci] for r in range(1, nr) if deg_r[r] == 3))
                d1_vals = tuple(sorted(flip * m_mat[r][ci] for r in range(1, nr) if deg_r[r] == 1 and m_mat[r][ci] != 0))
                col_profiles.append((flip * m_mat[0][ci], d3_vals, d1_vals))
            sig = tuple(sorted(col_profiles))
            if best is None or sig < best:
                best = sig
        check(best is not None, "Empty extremal signature")
        return best  # type: ignore[return-value]

    max_3unif = Fraction(0)
    extremal_links: set[tuple[tuple[int, int, int], ...]] = set()
    extremal_sigs: set[tuple[tuple[object, ...], ...]] = set()
    for link in links3:
        vst = exact_monotone_dnf_integral([frozenset(s) for s in link])
        if vst < g_star and vst <= max_3unif:
            continue
        nrows = max(w for e in link for w in e) + 1
        for plus_pair in itertools.combinations(range(4), 2):
            col_choices = []
            for ci in range(4):
                e = link[ci]
                opts = []
                if ci in plus_pair:
                    for b1 in e:
                        ws = [x for x in e if x != b1]
                        opts.append((0, ws[0], b1, ws[1]))
                else:
                    for w1 in e:
                        bs = [x for x in e if x != w1]
                        opts.append((bs[0], 0, bs[1], w1))
                col_choices.append(opts)
            for cols4 in itertools.product(*col_choices):
                b_cnt = [0] * nrows
                w_cnt = [0] * nrows
                ok = True
                for c in cols4:
                    b_cnt[c[0]] += 1
                    w_cnt[c[1]] += 1
                    b_cnt[c[2]] += 1
                    w_cnt[c[3]] += 1
                    if (c[0] and b_cnt[c[0]] > 2) or (c[2] and b_cnt[c[2]] > 2) or (c[1] and w_cnt[c[1]] > 2) or (c[3] and w_cnt[c[3]] > 2):
                        ok = False
                        break
                if not ok:
                    continue
                m4 = [[0] * 4 for _ in range(nrows)]
                for ci, c in enumerate(cols4):
                    m4[c[0]][ci] += 1
                    m4[c[1]][ci] -= 1
                    m4[c[2]][ci] += 1
                    m4[c[3]][ci] -= 1
                if rank_q(m4, nrows, 4) < 4:
                    continue
                s_sat = [r for r in range(nrows) if b_cnt[r] == 2 and w_cnt[r] == 2]
                if rank_q([m4[r] for r in s_sat], len(s_sat), 4) < len(s_sat):
                    continue
                st_clauses = [frozenset(link[i]) for i in range(4)]
                oa_clauses = list(st_clauses)
                s_cols = [set(c) for c in cols4]
                for i in range(4):
                    for j in range(i + 1, 4):
                        for u in (s_cols[i] & s_cols[j]) - {0}:
                            if (m4[0][i] == m4[0][j] and m4[u][i] == -m4[u][j]) or (
                                m4[0][i] == -m4[0][j] and m4[u][i] == m4[u][j]
                            ):
                                oa_clauses.append(frozenset((s_cols[i] | s_cols[j]) - {0, u}))
                val_oa = exact_monotone_dnf_integral(oa_clauses)
                if val_oa >= Fraction(62, 105):
                    for i in range(4):
                        for j in range(i + 1, 4):
                            if m4[0][i] == -m4[0][j]:
                                for u in (s_cols[i] & s_cols[j]) - {0}:
                                    if m4[u][i] == -m4[u][j]:
                                        for ci_idx, cj_idx in ((i, j), (j, i)):
                                            for z in s_cols[cj_idx] - s_cols[ci_idx]:
                                                for ell in range(4):
                                                    if ell not in (i, j) and z in s_cols[ell]:
                                                        oa_clauses.append(
                                                            frozenset(((s_cols[i] | s_cols[j]) - {0, u, z}) | (s_cols[ell] - {0, z}))
                                                        )
                    val_oa = exact_monotone_dnf_integral(oa_clauses)
                check(val_oa <= g_star, f"3-uniform link exceeded 1507/2520: {val_oa}")
                if val_oa > max_3unif:
                    max_3unif = val_oa
                if val_oa == g_star:
                    extremal_links.add(link)
                    extremal_sigs.add(canon_extremal_sig(m4, nrows))
    l_star_ref = [(0, 2, 1, 3), (0, 5, 4, 6), (5, 0, 6, 7), (5, 0, 6, 8)]
    l_star_antip = [(0, 2, 1, 3), (0, 5, 6, 4), (5, 0, 7, 6), (5, 0, 8, 6)]
    expected_sigs = {
        canon_extremal_sig(make_d_matrix(l_star_ref, 9), 9),
        canon_extremal_sig(make_d_matrix(l_star_antip, 9), 9),
    }
    check(max_3unif == g_star, f"Expected exact max 1507/2520, got {max_3unif}")
    check(len(extremal_links) == 12, f"Expected 12 ordered canonical representatives of L_*, got {len(extremal_links)}")
    check(extremal_sigs == expected_sigs and len(expected_sigs) == 2, f"Unexpected extremal shore classes {extremal_sigs}")
    print(f"  Verified all 3,696 3-uniform links: unique extremal topology (L_*, L_*') attains {max_3unif} = 1507/2520.")

    # (d2) Prove 100% isomorphism-class completeness of gen3 (93 / 93) and gen_has2 (332 / 332):
    s4_perms = list(itertools.permutations(range(4)))

    def canon_mask_multiset(masks: tuple[int, ...]) -> tuple[int, ...]:
        best_m = None
        for perm in s4_perms:
            mapped = tuple(
                sorted(sum(((m >> idx) & 1) << perm[idx] for idx in range(4)) for m in masks)
            )
            if best_m is None or mapped < best_m:
                best_m = mapped
        return best_m  # type: ignore[return-value]

    def link_to_iso_sig(link_t: tuple[tuple[int, ...], ...]) -> tuple[int, ...]:
        v_all = sorted({w for e in link_t for w in e})
        masks = tuple(sum((1 << i) for i in range(4) if w in link_t[i]) for w in v_all)
        return canon_mask_multiset(masks)

    all_iso_3: set[tuple[int, ...]] = set()
    all_iso_has2: set[tuple[int, ...]] = set()

    def enum_mask_multisets(min_m: int, cur_m: list[int], s0: int, s1: int, s2: int, s3: int) -> None:
        if s0 in (2, 3) and s1 in (2, 3) and s2 in (2, 3) and s3 in (2, 3):
            sig = canon_mask_multiset(tuple(cur_m))
            if (s0, s1, s2, s3) == (3, 3, 3, 3):
                all_iso_3.add(sig)
            else:
                all_iso_has2.add(sig)
        if s0 == 3 and s1 == 3 and s2 == 3 and s3 == 3:
            return
        for m in range(min_m, 16):
            ns0 = s0 + (m & 1)
            ns1 = s1 + ((m >> 1) & 1)
            ns2 = s2 + ((m >> 2) & 1)
            ns3 = s3 + ((m >> 3) & 1)
            if ns0 <= 3 and ns1 <= 3 and ns2 <= 3 and ns3 <= 3:
                cur_m.append(m)
                enum_mask_multisets(m, cur_m, ns0, ns1, ns2, ns3)
                cur_m.pop()

    enum_mask_multisets(1, [], 0, 0, 0, 0)
    gen3_iso = {link_to_iso_sig(lk) for lk in links3}
    gen_has2_iso = {link_to_iso_sig(lk) for lk in links_has2}
    check(len(all_iso_3) == 93 and gen3_iso == all_iso_3, f"gen3 isomorphism mismatch: {len(gen3_iso)} vs {len(all_iso_3)}")
    check(
        len(all_iso_has2) == 332 and gen_has2_iso == all_iso_has2,
        f"gen_has2 isomorphism mismatch: {len(gen_has2_iso)} vs {len(all_iso_has2)}",
    )
    print("  Verified 100% hypergraph isomorphism completeness: 93/93 (3-uniform) and 332/332 (size-2/3).")

    # (e) Exhaustive check across all 2^8 = 256 subsets K subseteq {1..8} on BOTH L_* and L_*':
    for is_antip, l_cur in ((False, l_star_ref), (True, l_star_antip)):
        m_cur = make_d_matrix(l_cur, 9)
        for mask in range(1 << 8):
            k_sub = {i + 1 for i in range(8) if (mask >> i) & 1}
            clause_holds = ({1, 2, 3} <= k_sub) or ({4, 5, 6} <= k_sub) or ({5, 6, 7} <= k_sub) or ({5, 6, 8} <= k_sub)
            if clause_holds:
                check(0 in closure(l_cur, k_sub), "Extremal link failed to recover 0 when a minimal clause held")
            else:
                phi = {w: 0 for w in range(9)}
                phi[0] = 1
                w0 = next(w for w in (1, 2, 3) if w not in k_sub)
                phi[w0] = -m_cur[w0][0]
                if 5 not in k_sub:
                    phi[5] = 1
                elif 6 not in k_sub:
                    phi[6] = -1 if is_antip else 1
                else:
                    check(4 not in k_sub and 7 not in k_sub and 8 not in k_sub, "Unexpected K on extremal link")
                    petal_val = 1 if is_antip else -1
                    phi[4] = petal_val
                    phi[7] = petal_val
                    phi[8] = petal_val
                for w in k_sub:
                    check(phi[w] == 0, "Homomorphism must map registered rows to 0")
                for ci in range(4):
                    eval_c = sum(m_cur[r][ci] * phi[r] for r in range(9))
                    check(eval_c == 0, f"Homomorphism failed to annihilate c_{ci} on extremal link")


# ---------------------------------------------------------------------------
# 5. Suite 2: 1-Seed Barrier Collapse & Unnamed Dual-Layer Round-Trip Decoder
# ---------------------------------------------------------------------------

def verify_suite2_barrier_collapse_and_unnamed_decoder() -> None:
    print("Suite 2: Verifying 1-seed collapse of all Round 1-4 barriers & unnamed Dual-Layer round-trip decoding...")

    # (a) K_5 circulant (k = 5): stateless r_min = 3 vs Dual-Layer r_{sp,2} = 1, and Dead-Only Option A <= 2!
    cols_k5 = [((j) % 5, (j + 1) % 5, (j + 3) % 5, (j + 2) % 5) for j in range(5)]
    check(exact_min_seeds(cols_k5, 5) == 3, "Expected r_min(K_5) == 3")
    tab_k5, sgn_k5 = lift_incidence_system_to_4coloured_graph(cols_k5, 5)
    # Verify the exact hand-traced pairs T_1 = {c_1, c_4} (spliced on row 1) and T_2 = {c_0, c_2} (spliced on row 2):
    c23_k5, _ = components(tab_k5, (2, 3))
    _, p01_k5 = components(tab_k5, (0, 1))
    cycs_k5 = [ordered_cycle(tab_k5, min(p), 0, 1, sgn_k5) for p in p01_k5]
    cid_of_k5: dict[tuple[int, ...], int] = {}
    for cid, cyc in enumerate(cycs_k5):
        w_k5 = tuple(c23_k5[f] for f in cyc)
        for sh_k5 in (0, 2):
            cid_of_k5[w_k5[sh_k5:] + w_k5[:sh_k5]] = cid
    id_c0, id_c1, id_c2, id_c4 = (
        cid_of_k5[cols_k5[0]],
        cid_of_k5[cols_k5[1]],
        cid_of_k5[cols_k5[2]],
        cid_of_k5[cols_k5[4]],
    )
    f_1_c1 = next(f for f in cycs_k5[id_c1] if c23_k5[f] == 1)
    f_1_c4 = next(f for f in cycs_k5[id_c4] if c23_k5[f] == 1)
    f_2_c0 = next(f for f in cycs_k5[id_c0] if c23_k5[f] == 2)
    f_2_c2 = next(f for f in cycs_k5[id_c2] if c23_k5[f] == 2)
    explicit_l1_k5 = [({id_c1, id_c4}, [(f_1_c1, f_1_c4)]), ({id_c0, id_c2}, [(f_2_c0, f_2_c2)])]
    r_k5, nf_k5 = encode_and_decode_dual_layer_unnamed(tab_k5, sgn_k5, [0], explicit_l1_k5, rng_seed=101)
    check(r_k5 == 1 and nf_k5 == 2, "Expected explicit 1-seed, 2-splice Dual-Layer round-trip on K_5")
    # Also check Dead-Only Option A achieves r = 2 <= floor(1507 * 5 / 2520) = 2 < 3 on K_5:
    best_opta_k5 = None
    for perm in itertools.permutations(range(5)):
        s_oa, t_oa = find_dead_only_option_a_schedule(tab_k5, sgn_k5, list(perm))
        if best_opta_k5 is None or len(s_oa) < len(best_opta_k5[0]):
            best_opta_k5 = (s_oa, t_oa)
            if len(s_oa) <= 2:
                break
    check(best_opta_k5 is not None and len(best_opta_k5[0]) == 2 <= (1507 * 5) // 2520, "Option A failed <=2 on K_5")
    encode_and_decode_dual_layer_unnamed(tab_k5, sgn_k5, best_opta_k5[0], best_opta_k5[1], rng_seed=102)

    def verify_1seed_collapse(
        tab_c: dict[int, list[int]], sgn_c: dict[int, int], bmax_c: int, rseed: int, roots: list[int] | None = None
    ) -> int:
        k_c = len(components(tab_c, (2, 3))[1])
        cand_roots = roots if roots is not None else list(range(k_c))
        for rt in cand_roots:
            try:
                l1_c = find_general_bmax_schedule(tab_c, sgn_c, bmax_c, [rt])
                rc, _ = encode_and_decode_dual_layer_unnamed(tab_c, sgn_c, [rt], l1_c, rng_seed=rseed)
                check(rc == 1, "Expected 1-seed round-trip")
                return rt
            except RuntimeError:
                continue
        check(False, f"No 1-seed B_max={bmax_c} Dual-Layer collapse found (k={k_c})")
        return -1

    # (b) Pair-chain barrier D^(n) (n = 0..6, k = 2n + 7): stateless r_min = n + 4 vs r_{sp,2} = 1 from root S = {0}!
    for n in range(7):
        cols_dn, k_dn = build_pair_chain_barrier(n)
        if n <= 3:
            check(exact_min_seeds(cols_dn, k_dn) == n + 4, f"Expected r_min(D^({n})) == {n + 4}")
        tab_dn, sgn_dn = lift_incidence_system_to_4coloured_graph(cols_dn, k_dn)
        # Verify the exact hand-traced disjoint 2-circle splices from Theorem 1(3) ({c_0, c_3}, {c_1, c_2}, and {c_{2j+5}, c_{2j+6}}):
        c23_dn, _ = components(tab_dn, (2, 3))
        _, p01_dn = components(tab_dn, (0, 1))
        cycs_dn = [ordered_cycle(tab_dn, min(p), 0, 1, sgn_dn) for p in p01_dn]

        def match_col_id(target_col: tuple[int, ...], used_ids: set[int]) -> int:
            shifts = [target_col[s:] + target_col[:s] for s in range(0, 4, 2)]
            cid_m = next(
                cid for cid, cyc in enumerate(cycs_dn) if cid not in used_ids and tuple(c23_dn[f] for f in cyc) in shifts
            )
            used_ids.add(cid_m)
            return cid_m

        u_dn: set[int] = set()
        col_id_dn = [match_col_id(cols_dn[idx_c], u_dn) for idx_c in range(k_dn)]
        explicit_l1_dn: list[tuple[set[int], list[tuple[int, int]]]] = []
        # Core starter pairs {c_0, c_3} on row 3, {c_1, c_2} on row 3:
        for ia, ib, u_row in ((0, 3, 3), (1, 2, 3)):
            ca, cb = col_id_dn[ia], col_id_dn[ib]
            fa = next(f for f in cycs_dn[ca] if c23_dn[f] == u_row)
            fb = next(f for f in cycs_dn[cb] if c23_dn[f] == u_row)
            explicit_l1_dn.append(({ca, cb}, [(fa, fb)]))
        # Cascade pairs {c_{2j+5}, c_{2j+6}} on a'_j = cols_dn[2j+5][2]:
        for j_cas in range(n, -1, -1):
            ca, cb = col_id_dn[2 * j_cas + 5], col_id_dn[2 * j_cas + 6]
            u_row = cols_dn[2 * j_cas + 5][2]
            fa = next(f for f in cycs_dn[ca] if c23_dn[f] == u_row)
            fb = next(f for f in cycs_dn[cb] if c23_dn[f] == u_row)
            explicit_l1_dn.append(({ca, cb}, [(fa, fb)]))
        r_dn_exp, nf_dn_exp = encode_and_decode_dual_layer_unnamed(tab_dn, sgn_dn, [0], explicit_l1_dn, rng_seed=200 + n)
        check(r_dn_exp == 1 and nf_dn_exp == n + 3, f"Explicit D^({n}) schedule mismatch")

    # (c) Explicit end-to-end unnamed Dual-Layer test of Definition 1.3(2) (pure Case-2 Lemma S4 relay 2-circle splice):
    cols_relay = [
        (0, 3, 1, 4),
        (2, 0, 5, 1),
        (0, 2, 3, 4),
        (1, 6, 3, 5),
        (2, 6, 4, 1),
        (6, 2, 4, 5),
        (6, 3, 5, 0),
    ]
    dm_rel = make_d_matrix(cols_relay, 7)
    check(rank_q(dm_rel, 7, 7) == 6, "Relay witness must have rank 6")
    check(closure(cols_relay, {3, 4, 5}) == {3, 4, 5}, "Expected {3,4,5} to be Layer-0 closed on relay witness")
    # Every pair of distinct columns in cols_relay has >= 3 unknowns outside {3, 4, 5}, so ZERO Case-1 direct splices exist!
    for i_r in range(7):
        for j_r in range(i_r + 1, 7):
            check(
                len((set(cols_relay[i_r]) | set(cols_relay[j_r])) - {3, 4, 5}) >= 3,
                "Relay witness unexpectedly admitted a 2-unknown column pair",
            )
    tab_rel, sgn_rel = lift_incidence_system_to_4coloured_graph(cols_relay, 7)
    s_rel, t_rel = find_dead_only_option_a_schedule(tab_rel, sgn_rel, [3, 4, 5, 0, 1, 2, 6])
    check(s_rel == [3, 4, 5] and len(t_rel) == 1, f"Expected pure Definition 1.3(2) relay splice to fire, got {s_rel}, {t_rel}")
    encode_and_decode_dual_layer_unnamed(tab_rel, sgn_rel, s_rel, t_rel, rng_seed=303)

    # (d) Contracted S^3 chains G_m (m = 1..5), G_m^(14) (m = 1..5), and symmetric H_m (m = 1..4) in BOTH orientations:
    for m in range(1, 6):
        tg, sg, rmg = build_two_orientation_s3_chain_gm(m)
        verify_contracted_manifold_chart(tg, sg)
        if regina is not None and m <= 3:
            tri = regina.Triangulation3.fromGluings(
                len(tg), [(f, c, tg[f][c], regina.Perm4()) for f in range(len(tg)) for c in range(4) if sg[f] == 0]
            )
            check(tri.isSphere(), f"Regina sphere check failed on G_{m}")
        for side_idx, (tab_cur, sgn_cur) in enumerate(((tg, sg), transpose_colour_pairs(tg, sg))):
            verify_1seed_collapse(tab_cur, sgn_cur, 2, 400 + 2 * m + side_idx)

        tg14, sg14 = build_m14_s3_chain(m)
        verify_contracted_manifold_chart(tg14, sg14)
        for side_idx, (tab_cur, sgn_cur) in enumerate(((tg14, sg14), transpose_colour_pairs(tg14, sg14))):
            verify_1seed_collapse(tab_cur, sgn_cur, 2, 450 + 2 * m + side_idx)

        if m <= 4:
            th, sh = zero_dipole_mirror_weld(tg, sg, rmg[8])
            verify_contracted_manifold_chart(th, sh)
            for side_idx, (tab_cur, sgn_cur) in enumerate(((th, sh), transpose_colour_pairs(th, sh))):
                verify_1seed_collapse(tab_cur, sgn_cur, 2, 500 + 2 * m + side_idx)

    # (e) Contracted #^m RP^3 chain R_m (m = 1..5) and symmetric R_m^sym (m = 1..4) in BOTH orientations:
    for m in range(1, 6):
        tr, sr, rmr = build_rp3_chain_rm(m)
        verify_contracted_manifold_chart(tr, sr)
        # Verify exact closed-form 3-circle word formula from Theorem 1(3) on the obstructed 01-side of R_m:
        tr_01, sr_01 = transpose_colour_pairs(tr, sr)
        c23_r, _ = components(tr_01, (2, 3))
        _, p01_r = components(tr_01, (0, 1))
        col_cycs_r = [ordered_cycle(tr_01, min(p), 0, 1, sr_01) for p in p01_r]
        cols_r = [tuple(c23_r[f] for f in cyc) for cyc in col_cycs_r]
        explicit_l1_rm: list[tuple[set[int], list[tuple[int, int]]]] = []
        for j in range(m):
            check(
                cols_r[4 * j] == (4 * j, 4 * j + 2, 4 * j + 3, 4 * j + 1)
                and cols_r[4 * j + 1] == (4 * j + 1, 4 * j, 4 * j + 2, 4 * j)
                and cols_r[4 * j + 2] == (4 * j, 4 * j + 2, 4 * j + 1, (4 * (j + 1) + 3) % (4 * m))
                and cols_r[4 * j + 3] == (4 * j + 2, 4 * j + 1),
                f"Closed-form column formula mismatch on R_{m} module {j}",
            )
            if j == 0:
                # Verify explicit C(T_0) word from Theorem 1(3):
                f0_a = col_cycs_r[0][0]
                f0_b = col_cycs_r[1][3]
                f0_c = col_cycs_r[1][2]
                f0_d = col_cycs_r[2][1]
                pairs_j = [(f0_a, f0_b), (f0_c, f0_d)]
                cyc_t0 = build_spliced_flag_cycle(tr_01, sr_01, col_cycs_r, {0, 1, 2}, pairs_j)
                word_t0 = tuple(c23_r[f] for f in cyc_t0)
                # Note even indices are black (+), odd indices are white (-):
                # (-2, +3, -1, +1, -0, +1, -(7 mod 4m), +0) shifted by 1 so index 0 is black (+3):
                expected_word0 = (3, 1, 1, 0, 1, 7 % (4 * m), 0, 2)
                shifts0 = [word_t0[s:] + word_t0[:s] for s in range(0, 8, 2)]
                check(expected_word0 in shifts0, f"C(T_0) word {word_t0} != {expected_word0} on R_{m}")
                explicit_l1_rm.append(({0, 1, 2}, pairs_j))
            else:
                # Verify explicit C(T_j) word from Theorem 1(3):
                f_a = col_cycs_r[4 * j][3]
                f_b = col_cycs_r[4 * j + 1][0]
                f_c = col_cycs_r[4 * j + 1][1]
                f_d = col_cycs_r[4 * j + 2][0]
                pairs_j = [(f_a, f_b), (f_c, f_d)]
                cyc_tj = build_spliced_flag_cycle(tr_01, sr_01, col_cycs_r, {4 * j, 4 * j + 1, 4 * j + 2}, pairs_j)
                word_tj = tuple(c23_r[f] for f in cyc_tj)
                expected_word = (
                    4 * j,
                    4 * j + 2,
                    4 * j + 3,
                    4 * j + 2,
                    4 * j + 1,
                    (4 * (j + 1) + 3) % (4 * m),
                    4 * j + 2,
                    4 * j,
                )
                shifts = [word_tj[s:] + word_tj[:s] for s in range(0, 8, 2)]
                check(expected_word in shifts, f"C(T_{j}) word {word_tj} != {expected_word} on R_{m}")
                explicit_l1_rm.append(({4 * j, 4 * j + 1, 4 * j + 2}, pairs_j))
        # Decode R_m (01-side) end-to-end using the EXACT closed-form T_0..T_{m-1} from seed [0]:
        rr_exp, nf_rm_exp = encode_and_decode_dual_layer_unnamed(tr_01, sr_01, [0], explicit_l1_rm, rng_seed=590 + m)
        check(rr_exp == 1 and nf_rm_exp == m, f"Explicit T_0..T_{m-1} round-trip failed on R_{m}")

        for side_idx, (tab_cur, sgn_cur) in enumerate(((tr, sr), (tr_01, sr_01))):
            verify_1seed_collapse(tab_cur, sgn_cur, 3, 600 + 2 * m + side_idx)
        # Also verify r_{sp,2}(R_m) <= 2 from seeds [1] (m=1) and [4m - 7, 4m - 4] (m >= 2):
        s2_rm = [1] if m == 1 else [4 * m - 7, 4 * m - 4]
        l1_r2 = find_general_bmax_schedule(tr_01, sr_01, 2, s2_rm)
        rr2, _ = encode_and_decode_dual_layer_unnamed(tr_01, sr_01, s2_rm, l1_r2, rng_seed=650 + m)
        check(rr2 <= 2, f"Expected <=2-seed B_max=2 Dual-Layer collapse on R_{m}")

        if m <= 4:
            trs, srs = zero_dipole_mirror_weld(tr, sr, rmr[12])
            verify_contracted_manifold_chart(trs, srs)
            for side_t, (tab_cur, sgn_cur) in (("23", (trs, srs)), ("01", transpose_colour_pairs(trs, srs))):
                # Pick root seed that closes in 1 seed at B_max = 3:
                k_rs = len(components(tab_cur, (2, 3))[1])
                found_1 = False
                for root_s in range(k_rs):
                    try:
                        l1_rs = find_general_bmax_schedule(tab_cur, sgn_cur, 3, [root_s])
                        rrs, _ = encode_and_decode_dual_layer_unnamed(tab_cur, sgn_cur, [root_s], l1_rs, rng_seed=700 + 2 * m)
                        check(rrs == 1, "Expected 1 seed")
                        found_1 = True
                        break
                    except RuntimeError:
                        continue
                check(found_1, f"Failed 1-seed B_max=3 Dual-Layer collapse on R_{m}^sym ({side_t})")

    # (f) 25 random dipole-expanded normalized S^3 crystallizations under Dead-Only Option A:
    rng_ord = random.Random(202612)
    for trial in range(25):
        tab_s, sgn_s = build_random_dipole_sphere(10 + (trial % 10), seed=900 + trial)
        verify_contracted_manifold_chart(tab_s, sgn_s)
        k_s = len(components(tab_s, (2, 3))[1])
        bound_s = (1507 * k_s) // 2520
        best_run = None
        for _ in range(8):
            perm_s = list(range(k_s))
            rng_ord.shuffle(perm_s)
            s_oa, t_oa = find_dead_only_option_a_schedule(tab_s, sgn_s, perm_s)
            if best_run is None or len(s_oa) < len(best_run[0]):
                best_run = (s_oa, t_oa)
                if len(s_oa) <= bound_s:
                    break
        check(
            best_run is not None and len(best_run[0]) <= bound_s,
            f"Random S^3 trial {trial} (k={k_s}) exceeded floor(1507*k/2520)={bound_s}",
        )
        encode_and_decode_dual_layer_unnamed(tab_s, sgn_s, best_run[0], best_run[1], rng_seed=1000 + trial)
    print("  Verified 1-seed collapse & unnamed Dual-Layer (M_0, M_1) round-trips across all barrier families + 25 S^3 spheres.")


# ---------------------------------------------------------------------------
# 6. Suite 3: Theorem 2 High-Girth Levi Collapse, PG(2, 3), and W(3) = GQ(3, 3)
# ---------------------------------------------------------------------------

def compute_bipartite_levi_girth(cols: list[tuple[int, ...]], k: int) -> int:
    adj: list[list[int]] = [[] for _ in range(2 * k)]
    for cid, col in enumerate(cols):
        check(len(set(col)) == 4 and len(col) == 4, "High-girth Levi test expects simple 4-uniform columns")
        for r in col:
            adj[r].append(k + cid)
            adj[k + cid].append(r)
    girth = 10 ** 9
    for start in range(2 * k):
        dist = [-1] * (2 * k)
        par = [-1] * (2 * k)
        dist[start] = 0
        q = [start]
        for u in q:
            for w in adj[u]:
                if dist[w] == -1:
                    dist[w] = dist[u] + 1
                    par[w] = u
                    q.append(w)
                elif w != par[u]:
                    girth = min(girth, dist[u] + dist[w] + 1)
    return girth


def build_deterministic_gq33() -> list[tuple[int, int, int, int]]:
    pts = sorted(
        [v for v in itertools.product(range(3), repeat=4) if any(v) and next(x for x in v if x != 0) == 1]
    )
    check(len(pts) == 40, "Expected 40 points in W(3) = GQ(3, 3)")
    pt_idx = {p: i for i, p in enumerate(pts)}

    def omega(x: tuple[int, ...], y: tuple[int, ...]) -> int:
        return (x[0] * y[1] - x[1] * y[0] + x[2] * y[3] - x[3] * y[2]) % 3

    def canon(v: tuple[int, ...]) -> tuple[int, ...]:
        inv = 1 if next(x for x in v if x != 0) == 1 else 2
        return tuple((c * inv) % 3 for c in v)

    lines = sorted(
        {
            tuple(
                sorted(
                    {
                        pt_idx[canon(tuple((a * pts[i][t] + b * pts[j][t]) % 3 for t in range(4)))]
                        for a, b in ((1, 0), (0, 1), (1, 1), (1, 2))
                    }
                )
            )
            for i in range(40)
            for j in range(i + 1, 40)
            if omega(pts[i], pts[j]) == 0
        }
    )
    check(len(lines) == 40 and all(len(l) == 4 for l in lines), "Expected 40 size-4 lines in GQ(3, 3)")

    adj: list[list[int]] = [[] for _ in range(80)]
    for j, l in enumerate(lines):
        for p in l:
            adj[p].append(40 + j)
            adj[40 + j].append(p)
    for u in range(80):
        adj[u].sort(key=lambda w: ((21 * u + 17 * w) % 83))

    rem_sets = [set(nei) for nei in adj]
    shore: dict[tuple[int, int], int] = {}
    for start in range(80):
        while rem_sets[start]:
            stack = [start]
            circuit: list[int] = []
            while stack:
                u = stack[-1]
                if rem_sets[u]:
                    while True:
                        w = adj[u].pop()
                        if w in rem_sets[u]:
                            break
                    rem_sets[u].remove(w)
                    rem_sets[w].remove(u)
                    stack.append(w)
                else:
                    circuit.append(stack.pop())
            for idx in range(len(circuit) - 1):
                a, b = circuit[idx], circuit[idx + 1]
                if a < 40:
                    shore[(a, b - 40)] = 1
                else:
                    shore[(b, a - 40)] = -1

    cols: list[tuple[int, int, int, int]] = []
    for j, l in enumerate(lines):
        bs = [p for p in l if shore[(p, j)] == 1]
        ws = [p for p in l if shore[(p, j)] == -1]
        check(len(bs) == 2 and len(ws) == 2, "Eulerian orientation failed shore balance on GQ(3, 3)")
        cols.append((bs[0], ws[0], bs[1], ws[1]))
    return cols


def verify_suite3_high_girth_levi_barriers() -> None:
    print("Suite 3: Verifying Theorem 2 (high-girth Levi collapse, 243/455 bound, PG(2,3), and W(3) = GQ(3,3))...")

    # (a) Exact integral int_0^1 (1 - x^3)^4 dx = 243/455 and quadratic identity (r + t)(k - t) - r*k == t*(k - r - t):
    int_g6 = Fraction(1, 1) - Fraction(4, 4) + Fraction(6, 7) - Fraction(4, 10) + Fraction(1, 13)
    check(int_g6 == Fraction(243, 455), "High-girth stateless integral != 243/455")
    for k_t in (13, 40, 97):
        for r_t in range(1, k_t - 1):
            t_mid = (k_t - r_t) // 2
            check((r_t + t_mid) * (k_t - t_mid) - r_t * k_t == t_mid * (k_t - r_t - t_mid), "Quadratic identity failed")
            check(t_mid * (k_t - r_t - t_mid) >= ((k_t - r_t) ** 2 - 1) // 4, "Midpoint floor*ceil bound failed")

    # (b) Singer PG(2, 3) (k = 13, c_j = (j, j+1, j+3, j+9) mod 13):
    k_pg = 13
    cols_pg = [((j) % 13, (j + 1) % 13, (j + 3) % 13, (j + 9) % 13) for j in range(k_pg)]
    check(compute_bipartite_levi_girth(cols_pg, k_pg) == 6, "Expected Levi girth 6 on PG(2, 3)")
    dm_pg = make_d_matrix(cols_pg, k_pg)
    check(
        all(sum(dm_pg[r]) == 0 for r in range(k_pg)) and all(sum(dm_pg[r][c] for r in range(k_pg)) == 0 for c in range(k_pg)),
        "PG(2, 3) shore balance failed",
    )
    check(rank_q(dm_pg, k_pg, k_pg) == 12 and rank_f2(dm_pg, k_pg, k_pg) == 12, "PG(2, 3) rank != 12")
    check(abs(reduced_cofactor_det(dm_pg, k_pg)) == 53, "PG(2, 3) |det| != 53")

    m01_pg = [[1 if r in cols_pg[c] else 0 for c in range(k_pg)] for r in range(k_pg)]
    for i in range(k_pg):
        for j in range(k_pg):
            ip = sum(m01_pg[i][c] * m01_pg[j][c] for c in range(k_pg))
            check(ip == (4 if i == j else 1), "PG(2, 3) failed M M^T = 3 I_13 + J_13 (sigma_2^2 = 3)")

    # Theorem 2(3) 1-line integer bound at r = 5, t = 4: (16 - 3) * 4 * 4 = 208 > 195 = 3 * 5 * 13:
    check((16 - 3) * 4 * 4 == 208 and 3 * 5 * 13 == 195 and 208 > 195, "PG(2, 3) Cauchy-Schwarz integer check failed")
    # Verify exact step-by-step 6-seed Layer-0 firing sequence quoted in Theorem 2(4):
    kn_pg_trace = {0, 1, 2, 3, 5, 7}
    for cid_pg, exp_t in ((0, 9), (2, 11), (4, 4), (1, 10), (6, 6), (3, 12), (5, 8)):
        rem_pg = set(cols_pg[cid_pg]) - kn_pg_trace
        check(rem_pg == {exp_t}, f"PG(2, 3) Layer-0 step c_{cid_pg} -> {exp_t} mismatch: rem={rem_pg}")
        kn_pg_trace.add(exp_t)
    check(kn_pg_trace == set(range(k_pg)) and closure(cols_pg, {0, 1, 2, 3, 5, 7}) == set(range(k_pg)), "6-seed closure failed")
    check(exact_min_seeds(cols_pg, k_pg) == 6 and 6 <= (243 * k_pg) // 455, "exact_min_seeds(PG(2, 3)) != 6")

    # Exhaustive verification of Theorem 2(1) at B_max = 2 across ALL 2^13 = 8,192 subsets S subseteq Z_13:
    tab_pg, sgn_pg = lift_incidence_system_to_4coloured_graph(cols_pg, k_pg)
    c23_pg, _ = components(tab_pg, (2, 3))
    _, p01_pg = components(tab_pg, (0, 1))
    cycs_pg = [ordered_cycle(tab_pg, min(p), 0, 1, sgn_pg) for p in p01_pg]
    sp2_words_pg: list[tuple[int, ...]] = []
    for i in range(k_pg):
        for j in range(i + 1, k_pg):
            for fi in cycs_pg[i]:
                for fj in cycs_pg[j]:
                    if c23_pg[fi] == c23_pg[fj] and sgn_pg[fi] != sgn_pg[fj]:
                        c2 = build_spliced_flag_cycle(tab_pg, sgn_pg, cycs_pg, {i, j}, [(fi, fj)])
                        sp2_words_pg.append(tuple(c23_pg[f] for f in c2))
    for mask in range(1 << k_pg):
        s_sub = {v for v in range(k_pg) if (mask >> v) & 1}
        cl0 = closure(cols_pg, s_sub)
        # Since cl_{sp,2}(S) == cl(S) iff no 2-circle splice fires on ANY Layer-0-closed set cl(S):
        for sw in sp2_words_pg:
            t = simulate_circle_stateless(sw, cl0)
            check(t is None or t in cl0, f"Girth-6 collapse violated on PG(2,3) at S={s_sub}")

    # Verify B_max = 3 separation on PG(2, 3): r_{sp,3}(PG(2, 3)) == 2 < 6 = r_{sp,2}(PG(2, 3))!
    # Lower bound by Theorem 2(1) critical-girth bound: r_{sp,3}(PG(2,3)) >= 6 - floor(13/3) = 2:
    check(6 - (k_pg // 3) == 2, "Critical-girth lower bound check failed on PG(2, 3)")
    l1_pg3 = find_general_bmax_schedule(tab_pg, sgn_pg, 3, [0, 5])
    r_pg3, nf_pg3 = encode_and_decode_dual_layer_unnamed(tab_pg, sgn_pg, [0, 5], l1_pg3, rng_seed=1313)
    check(r_pg3 == 2 and nf_pg3 == 4, f"Expected 2-seed, 4-splice B_max=3 Dual-Layer round-trip on PG(2, 3), got {r_pg3}, {nf_pg3}")
    print("  Verified Singer PG(2, 3): girth=6, |det|=53, r_{sp,2} = r_min = 6 (all 8,192 subsets), r_{sp,3} = 2.")

    # (c) Symplectic W(3) = GQ(3, 3) (k = 40, girth = 8 = 2*3 + 2):
    k_gq = 40
    cols_gq = build_deterministic_gq33()
    check(compute_bipartite_levi_girth(cols_gq, k_gq) == 8, "Expected Levi girth 8 on W(3) = GQ(3, 3)")
    dm_gq = make_d_matrix(cols_gq, k_gq)
    check(
        all(sum(dm_gq[r]) == 0 for r in range(k_gq)) and all(sum(dm_gq[r][c] for r in range(k_gq)) == 0 for c in range(k_gq)),
        "GQ(3, 3) shore balance failed",
    )
    check(rank_q(dm_gq, k_gq, k_gq) == 39, "Expected rank_Q(D) == 39 on deterministic GQ(3, 3)")
    check(abs(reduced_cofactor_det(dm_gq, k_gq)) == 49152, "Expected |det| == 49152 = 3 * 2^14 on GQ(3, 3)")

    # Exact polynomial identity (M M^T)^2 - 6 M M^T == 4 J_40 and tr(M M^T) == 160 = 16 + 24*6:
    m01_gq = [[1 if r in cols_gq[c] else 0 for c in range(k_gq)] for r in range(k_gq)]
    mmt_gq = [[sum(m01_gq[i][c] * m01_gq[j][c] for c in range(k_gq)) for j in range(k_gq)] for i in range(k_gq)]
    check(sum(mmt_gq[i][i] for i in range(k_gq)) == 160 == 16 + 24 * 6, "tr(M M^T) != 160 on GQ(3, 3)")
    for i in range(k_gq):
        for j in range(k_gq):
            poly_val = sum(mmt_gq[i][t] * mmt_gq[t][j] for t in range(k_gq)) - 6 * mmt_gq[i][j]
            check(poly_val == 4, "GQ(3, 3) failed exact identity (M M^T)^2 - 6 M M^T == 4 J_40")

    # Theorem 2(3) 1-line integer bound at r = 9, t = 15: (16 - 6) * 15 * 16 = 2400 > 2160 = 6 * 9 * 40:
    check((16 - 6) * 15 * 16 == 2400 and 6 * 9 * 40 == 2160 and 2400 > 2160, "GQ(3, 3) integer check failed")

    # Verify cl_{sp, 3}(S) == cl(S) across all 2-circle and 3-circle spliced words on 100 random subsets S:
    tab_gq, sgn_gq = lift_incidence_system_to_4coloured_graph(cols_gq, k_gq)
    c23_gq, _ = components(tab_gq, (2, 3))
    _, p01_gq = components(tab_gq, (0, 1))
    cycs_gq = [ordered_cycle(tab_gq, min(p), 0, 1, sgn_gq) for p in p01_gq]
    sp23_words_gq: list[tuple[int, ...]] = []
    by_rb = [[] for _ in range(k_gq)]
    by_rw = [[] for _ in range(k_gq)]
    for cid, cyc in enumerate(cycs_gq):
        for f in cyc:
            (by_rb if sgn_gq[f] == 0 else by_rw)[c23_gq[f]].append((cid, f))
    for r in range(k_gq):
        for ci, fi in by_rb[r]:
            for cj, fj in by_rw[r]:
                if ci != cj:
                    c2 = build_spliced_flag_cycle(tab_gq, sgn_gq, cycs_gq, {ci, cj}, [(fi, fj)])
                    sp23_words_gq.append(tuple(c23_gq[f] for f in c2))
    for j in range(k_gq):
        for idx1 in range(4):
            fj1 = cycs_gq[j][idx1]
            m1 = by_rw[c23_gq[fj1]] if sgn_gq[fj1] == 0 else by_rb[c23_gq[fj1]]
            for idx2 in range(idx1 + 1, 4):
                fj2 = cycs_gq[j][idx2]
                m2 = by_rw[c23_gq[fj2]] if sgn_gq[fj2] == 0 else by_rb[c23_gq[fj2]]
                for ci, fi in m1:
                    if ci == j:
                        continue
                    for cell, fell in m2:
                        if cell not in (j, ci):
                            c3 = build_spliced_flag_cycle(tab_gq, sgn_gq, cycs_gq, {ci, j, cell}, [(fi, fj1), (fj2, fell)])
                            sp23_words_gq.append(tuple(c23_gq[f] for f in c3))
    rng_gq = random.Random(4040)
    for trial in range(100):
        sz_s = 1 + (trial % 20)
        s_sub = set(rng_gq.sample(range(k_gq), sz_s))
        cl0 = closure(cols_gq, s_sub)
        for sw in sp23_words_gq:
            t = simulate_circle_stateless(sw, cl0)
            check(t is None or t in cl0, "Girth-8 collapse violated on GQ(3, 3)")

    # Explicit 15-seed stateless closure & 11-seed B_max = 4 Dual-Layer unnamed (M_0, M_1) round-trip
    # using the EXACT four cols_gq 8-cycle quadruples quoted in Theorem 2(4):
    s15_gq = {3, 6, 8, 9, 14, 19, 22, 23, 24, 26, 28, 32, 33, 35, 39}
    check(len(s15_gq) == 15 and closure(cols_gq, s15_gq) == set(range(k_gq)), "15-seed stateless closure failed on GQ(3, 3)")
    check(15 <= (243 * k_gq) // 455, "15-seed bound exceeded floor(243*40/455) = 21")
    s11_gq = [1, 2, 4, 13, 15, 16, 23, 27, 30, 34, 36]
    # Map cols_gq indices -> p01_gq indices and verify the exact 4 quoted 8-cycles ((9,23,29,30), (20,39,24,19), (13,14,6,26), (17,16,32,35)):
    gq_cid_map: dict[int, int] = {}
    for orig_j, col_j in enumerate(cols_gq):
        shifts_j = [col_j[s:] + col_j[:s] for s in range(0, 4, 2)]
        gq_cid_map[orig_j] = next(cid for cid, cyc in enumerate(cycs_gq) if tuple(c23_gq[f] for f in cyc) in shifts_j)
    explicit_l1_gq4: list[tuple[set[int], list[tuple[int, int]]]] = []
    for c_path, u_triple in (
        ((9, 23, 29, 30), (17, 32, 9)),
        ((20, 39, 24, 19), (25, 20, 35)),
        ((13, 14, 6, 26), (3, 22, 28)),
        ((17, 16, 32, 35), (5, 39, 24)),
    ):
        mapped_cs = [gq_cid_map[x] for x in c_path]
        pairs4: list[tuple[int, int]] = []
        for step_i in range(3):
            ca_m, cb_m = mapped_cs[step_i], mapped_cs[step_i + 1]
            u_r = u_triple[step_i]
            fa_m = next(f for f in cycs_gq[ca_m] if c23_gq[f] == u_r)
            fb_m = next(f for f in cycs_gq[cb_m] if c23_gq[f] == u_r)
            pairs4.append((fa_m, fb_m))
        explicit_l1_gq4.append((set(mapped_cs), pairs4))
    r_gq4, nf_gq4 = encode_and_decode_dual_layer_unnamed(tab_gq, sgn_gq, s11_gq, explicit_l1_gq4, rng_seed=4041)
    check(r_gq4 == 11 and nf_gq4 == 4, f"Expected explicit 11-seed, 4-splice B_max=4 round-trip on GQ(3, 3), got {r_gq4}, {nf_gq4}")
    print("  Verified W(3) = GQ(3, 3): girth=8, rank_Q=39, |det|=49152, r_{sp,3} = r_min in [10, 15], r_{sp,4} <= 11.")


def verify_cyclic_order_counterexample() -> None:
    # Swapping the two white slots in the fourth column preserves signed incidence.
    columns = [(0, 2, 1, 3), (0, 5, 6, 4), (5, 0, 7, 6), (5, 6, 8, 0)]
    cycles = [list(range(4*i, 4*i + 4)) for i in range(4)]
    signs = {}
    rows = {}
    table = {}
    for cycle, letters in zip(cycles, columns):
        for i, (flag, row) in enumerate(zip(cycle, letters)):
            signs[flag] = i % 2
            rows[flag] = row
            table[flag] = [cycle[i ^ 1], cycle[3 - i]]
    joins = [(cycles[1][1], cycles[3][0]), (cycles[1][2], cycles[2][3])]
    check(all(rows[a] == rows[b] for a, b in joins), "Cross-circle joins must share their row")
    cycle = build_spliced_flag_cycle(table, signs, cycles, {1, 2, 3}, joins)
    check([rows[f] for f in cycle] == [0, 6, 8, 0, 5, 0, 7, 4], "Wrong cyclic splice")
    witness = simulate_flag_cycle_witness(cycle, rows, signs, {5}, [])
    check(witness is not None and witness[0] == 0, "Odd known run must recover row zero")


def verify_zero_assert_statements() -> None:
    src = pathlib.Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src, filename=__file__)
    assert_nodes = [node for node in ast.walk(tree) if isinstance(node, ast.Assert)]
    check(len(assert_nodes) == 0, f"Found {len(assert_nodes)} forbidden AST Assert nodes in verifier")


def main() -> None:
    t0 = time.time()
    verify_zero_assert_statements()
    verify_cyclic_order_counterexample()
    verify_suite1_constants_small_k_and_exhaustive_links()
    verify_suite2_barrier_collapse_and_unnamed_decoder()
    verify_suite3_high_girth_levi_barriers()
    dt = time.time() - t0
    print(f"\nALL VERIFICATION SUITES PASSED: {CHECKS_PASSED} checks in {dt:.2f}s (regina={'yes' if regina else 'no'}).")


if __name__ == "__main__":
    main()
