#!/usr/bin/env python3
r"""
Standalone pure-Python verification for
worklogs/three-fifths-row-seed-bound-and-colour-symmetric-spheres.md.

Uses explicit check(...) assertions raising RuntimeError (no bare assert statements),
so identical verification runs execute under both `python3 -B` and `python3 -B -O`.

Verifies:
1. Suite 1 (Phi_4 Barrier-Epoch Potential, Lemma 1 Exhaustive Finite Cases, & Theorem 1 3/5 Bound):
   - Exhaustive hypergraph verification of Lemma 1(2) at Priority 2 (t, Delta) in {(2, 7), (3, 9)}
     (0 valid configurations with |D_killed| >= 9 or >= 12) and Lemma 1(4) at Priority 3b (delta_1 = 6)
     for (t, Delta) in {(2, 10), (3, 12), (4, 14)} (0 valid configurations reaching |D_killed| = 11, 14, 17,
     including all 6,552 degree-saturated placements across Subcases A, B, C at Delta = 14).
   - Epoch-by-epoch verification of Lemma 1(1)-(4) (including the Epoch Locality Principle),
     Phi_4(K) - Phi_4(K_next) >= 5 * Delta_r, and |S| <= floor((3*k + 1)/5) across 560+ randomized mixed
     2/4-flag and 4-regular QHS^3 systems (k = 1..24), K_5 circulant (k = 5, |S| = r_min = 3), pair-chain
     barriers D^(n) (n = 0..8, exact equality |S| = r_min = floor((3*k + 1)/5) at k in {7, 9, 11}),
     single-cascade, two-cascade, and eight-cascade barrier rings, and Remark 1's k = 18 witness.

2. Suite 2 (Theorem 2: Universal k <= 4 & k = 5, N <= 12 F_2 Singleton Closure, M_14^S3, N in {8..14} Classification, M_14, & R_m):
   - Exhaustive check of all 8^4 = 4,096 matrices in F_2^(3x4) (0 rank-3 zero-row-sum matrices with column
     weights in {0, 2, 3}), singleton closure cl({v_0}) = V from every root across shore-balanced
     2/4-flag F_2-full-rank systems at k in {1, 2, 3, 4} and k = 5, N in {10, 12}, and explicit verification
     of the sharp (k, N) = (5, 14) contracted S^3 stopping-block module M_14^S3 (together with G_m^(14) and H_m^(14)).
   - Exhaustive k = 4, rank_Q(D) = 3 digon-connector stopping-block classification across N in {8, 10, 12}
     (0 contracted 3-manifold completions with cl_01({c_3}) != C across 144, 720, and 7,200 rank-3 systems) and N = 14 (8,072
     symmetry-reduced rank-3 systems x 64 = 516,608 completions -> 512 contracted 3-manifold hits, 100%
     satisfying cl_01({c_3}) = {c_3}, |det| = 2, rank_F2(D) = 2, and has_colour_pair_exchange == True).
   - Explicit verification of M_14 (involutive colour-pair exchange tau, 3-step proper 2-dipole reduction
     {7, 10} -> {4, 11} -> {2, 13} to canonical 8-flag RP^3) and welded #^m RP^3 chain R_m (m = 1..6:
     N = 14m, k = 4m, |det| = 2^m, Z_m-cyclic 4-column formula, m stopping blocks B_j^RP3, explicit 1-seed
     and m-seed closures, and exact_min_seeds r_23 = 1, r_01 = m = k/4 for m = 1..4).

3. Suite 3 (Lemma 2, Theorem 3 Symmetric Chains H_m & R_m^sym, and Corollary 1 Unnamed Round-Trip Decoder):
   - Verification of H_m = G_m #_{u_0 <-> ~u_0} ~G_m (m = 1..6, N = 32m - 2, k = 10m - 1) and
     R_m^sym = R_m #_{u_0 <-> ~u_0} ~R_m (m = 1..6, N = 28m - 2, k = 8m - 1): contracted 3-manifold axioms,
     2/4-normalization with zero weld dipoles, explicit involutive colour-pair automorphism Phi and
     has_colour_pair_exchange == True for all m = 1..6 (vs. False on G_m and R_m for m >= 2), explicit
     proper dipole reduction of H_1 (30 flags) and H_2 (62 flags) to the canonical 2-flag S^3, all stopping
     blocks (B_j and ~W_{j,b}), explicit (2m - 1)-seed and m-seed closures, and exact_min_seeds
     r_23(H_m) = r_01(H_m) = 2m - 1 and r_23(R_m^sym) = r_01(R_m^sym) = m for m = 1, 2.
   - Full unnamed transposed-chart (M_0, M_1) persistent-jump + balanced-parenthesis encoder and randomized
     order-free decoder at r <= floor((3*k + 1)/5) across 25 random dipole-expanded normalized S^3
     crystallizations, R_m (m = 1..5), R_m^sym (m = 1..4), and both orientations of H_m (m = 1..4).
"""

from __future__ import annotations

from fractions import Fraction
import itertools
import math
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
# 1. Exact linear algebra, stateless closure, and crystallization primitives
# ---------------------------------------------------------------------------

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


def hyperedge_closure(seed_set: set[int], edges: list[frozenset[int]]) -> set[int]:
    kn = set(seed_set)
    ch = True
    while ch:
        ch = False
        for e in edges:
            diff = e - kn
            if len(diff) == 1:
                kn.update(diff)
                ch = True
    return kn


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

    for r in range(2, k + 1):
        nxt_min_last: dict[int, int] = {}
        for km, min_last in layer_min_last.items():
            for v in range(min_last + 1, k):
                if (km >> v) & 1:
                    continue
                cm = cl_mask(km | (1 << v))
                if cm == full_mask:
                    return r
                if cm not in seen_best:
                    if cm not in nxt_min_last or v < nxt_min_last[cm]:
                        nxt_min_last[cm] = v
        for cm in nxt_min_last:
            seen_best[cm] = r
        layer_min_last = nxt_min_last
    return k


def active_columns(cols: list[tuple[int, ...]], k_set: set[int]) -> set[int]:
    act: set[int] = set()
    for cid, col in enumerate(cols):
        d_sub: dict[int, int] = {}
        for idx, r in enumerate(col):
            if r not in k_set:
                d_sub[r] = d_sub.get(r, 0) + (1 if idx % 2 == 0 else -1)
        if any(v != 0 for v in d_sub.values()):
            act.add(cid)
    return act


def has_one_ge_two_step(cols: list[tuple[int, ...]], k: int, k_set: set[int]) -> int:
    if len(k_set) >= k:
        return 0
    for u in range(k):
        if u not in k_set and len(closure(cols, k_set | {u})) - len(k_set) >= 2:
            return 1
    return 0


def find_cascade_outgoing_cols(
    cols: list[tuple[int, ...]], k_set: set[int], triple: tuple[int, ...]
) -> dict[int, tuple[int, ...]] | None:
    t_set = set(triple)
    s3_cids = []
    for cid, col in enumerate(cols):
        if len(col) == 4:
            u_slots = [r for r in col if r not in k_set]
            if len(u_slots) == 3 and len(set(u_slots)) == 3 and set(u_slots) == t_set:
                s3_cids.append(cid)
    if len(s3_cids) != 3:
        return None
    if len(closure(cols, k_set | set(triple[:2]))) - len(k_set) != 3:
        return None
    out_map: dict[int, tuple[int, ...]] = {}
    out_cids: set[int] = set()
    for v in triple:
        other_cids = [cid for cid, col in enumerate(cols) if cid not in s3_cids and v in col]
        if len(other_cids) != 1:
            return None
        oc = other_cids[0]
        ocol = cols[oc]
        if len(ocol) != 4 or any(r in k_set for r in ocol) or len(set(ocol)) != 4:
            return None
        if set(ocol) & t_set != {v}:
            return None
        out_cids.add(oc)
        out_map[v] = ocol
    if len(out_cids) != 3:
        return None
    return out_map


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
    if signs[u2] == signs[u1]:
        table[u2][c_cut2] = x
        table[x][c_cut2] = u2
        table[v2][c_cut2] = y
        table[y][c_cut2] = v2
    else:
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


def has_colour_pair_exchange(table: dict[int, list[int]]) -> bool:
    """Test the connected four-coloured graph for an exchange of its two colour pairs."""
    root = min(table)
    for colours in itertools.permutations(range(4)):
        if set(colours[:2]) != {2, 3}:
            continue
        for target in table:
            image = {root: target}
            pending = [root]
            consistent = True
            while pending and consistent:
                flag = pending.pop()
                for colour, neighbour in enumerate(table[flag]):
                    required = table[image[flag]][colours[colour]]
                    if neighbour not in image:
                        image[neighbour] = required
                        pending.append(neighbour)
                    elif image[neighbour] != required:
                        consistent = False
                        break
            if consistent and len(set(image.values())) == len(table):
                return True
    return False


# ---------------------------------------------------------------------------
# 2. Theorem 1: Unmodified Enhanced Cascade-Bypass Epoch Algorithm & Phi_4
# ---------------------------------------------------------------------------

def enhanced_cascade_bypass_bootstrap_phi4(
    cols: list[tuple[int, ...]],
    k: int,
    root: int = 0,
    branch_stats: dict[str, int] | None = None,
) -> list[int]:
    if k == 1:
        check(closure(cols, {root}) == {0}, "k=1 root failed closure")
        return [root]

    k_cur = closure(cols, {root})
    seeds = [root]
    t0 = 0
    while len(k_cur) < k and has_one_ge_two_step(cols, k, k_cur) == 1:
        rem = [u for u in range(k) if u not in k_cur]
        best = max(((len(closure(cols, k_cur | {u})) - len(k_cur), -u) for u in rem))
        check(best[0] >= 2, "Expected (1, >=2) step in initial phase")
        u_pick = -best[1]
        seeds.append(u_pick)
        k_cur = closure(cols, k_cur | {u_pick})
        t0 += 1
        if branch_stats is not None:
            branch_stats["step_1_ge_2"] = branch_stats.get("step_1_ge_2", 0) + 1

    if len(k_cur) < k:
        act0 = active_columns(cols, k_cur)
        u0 = k - len(k_cur)
        check(len(act0) >= u0 + 1, "Lemma 1(1) |C_act| >= u + 1 failed at K^(0)")
        phi4_0 = 4 * u0 - len(act0)
        check(phi4_0 <= 3 * u0 - 1 and phi4_0 <= 3 * k - 4 - 6 * t0, "Initial Phi_4 bound failed")

    while len(k_cur) < k:
        check(has_one_ge_two_step(cols, k, k_cur) == 0, "Epoch must start at I(K) == 0 barrier state")
        act_start = active_columns(cols, k_cur)
        dead_start = set(range(k)) - act_start
        u_start = k - len(k_cur)
        check(len(act_start) >= u_start + 1, "Active column rank bound failed at epoch start")
        phi4_start = 4 * u_start - len(act_start)

        c3_triples: dict[tuple[int, ...], int] = {}
        c3_cids: set[int] = set()
        c4_cols: list[tuple[int, ...]] = []
        c4_cids: set[int] = set()
        for cid in sorted(act_start):
            col = cols[cid]
            check(len(col) == 4, "Active column at I(K)==0 must have length 4")
            u_slots = [r for r in col if r not in k_cur]
            check(len(u_slots) in (3, 4) and len(set(u_slots)) == len(u_slots), "Distinct U-rows failed")
            if len(u_slots) == 3:
                tr = tuple(sorted(u_slots))
                c3_triples[tr] = c3_triples.get(tr, 0) + 1
                c3_cids.add(cid)
            else:
                c4_cols.append(tuple(sorted(u_slots)))
                c4_cids.add(cid)
        check(len(c3_triples) > 0 and all(cnt <= 3 for cnt in c3_triples.values()) and u_start >= 4, "Barrier invariants failed")

        # Priority 1: (2, >= 4) step
        cand_pairs: set[tuple[int, int]] = set()
        for tr in c3_triples:
            for pair in itertools.combinations(tr, 2):
                cand_pairs.add(pair)
        for q4 in c4_cols:
            for pair in itertools.combinations(q4, 2):
                cand_pairs.add(pair)
        best2_ge4 = None
        for pair in sorted(cand_pairs):
            cl_p = closure(cols, k_cur | set(pair))
            g = len(cl_p) - len(k_cur)
            if g >= 4 and (best2_ge4 is None or g > best2_ge4[0]):
                best2_ge4 = (g, pair, cl_p)

        if best2_ge4 is not None:
            kind = "P1_2_ge_4"
            add_seeds = list(best2_ge4[1])
            k_mid = best2_ge4[2]
            if branch_stats is not None:
                branch_stats["P1_2_ge_4"] = branch_stats.get("P1_2_ge_4", 0) + 1
        else:
            # Priority 2: non-cascade (2, 3) step
            non_casc = []
            casc_list = []
            for tr, s3_cnt in sorted(c3_triples.items()):
                out_m = find_cascade_outgoing_cols(cols, k_cur, tr)
                if out_m is None:
                    cl_tr = closure(cols, k_cur | set(tr[:2]))
                    check(len(cl_tr) - len(k_cur) == 3, "Expected gain 3 on non-cascade C_3 triple")
                    ind1 = has_one_ge_two_step(cols, k, cl_tr)
                    if s3_cnt == 3:
                        check(ind1 == 1, "Non-cascade s_3(T)==3 must satisfy I(K u T) == 1")
                    non_casc.append((s3_cnt - ind1, s3_cnt, tr, cl_tr))
                else:
                    casc_list.append((tr, out_m))

            if non_casc:
                non_casc.sort()
                _, s3_cnt, tr, k_mid = non_casc[0]
                kind = f"P2_2_3_s3={s3_cnt}"
                add_seeds = list(tr[:2])
                if branch_stats is not None:
                    branch_stats["P2_2_3_non_cascade"] = branch_stats.get("P2_2_3_non_cascade", 0) + 1
            else:
                # Priority 3a: (3, >= 5) screen across 3-row subsets of active C_4(K) columns
                cand_3: set[tuple[int, int, int]] = set()
                for q4 in c4_cols:
                    for sub3 in itertools.combinations(q4, 3):
                        cand_3.add(sub3)
                best3_ge5 = None
                for sub3 in sorted(cand_3):
                    cl3 = closure(cols, k_cur | set(sub3))
                    g3 = len(cl3) - len(k_cur)
                    if g3 >= 5 and (best3_ge5 is None or g3 > best3_ge5[0]):
                        best3_ge5 = (g3, sub3, cl3)
                if best3_ge5 is not None:
                    kind = "P3a_3_ge_5"
                    add_seeds = list(best3_ge5[1])
                    k_mid = best3_ge5[2]
                    if branch_stats is not None:
                        branch_stats["P3a_3_ge_5"] = branch_stats.get("P3a_3_ge_5", 0) + 1
                else:
                    # Priority 3b: 4-seed cascade bypass
                    tr, out_m = casc_list[0]
                    a1, b1, _ = tr
                    xyz = [r for r in out_m[a1] if r != a1]
                    check(len(xyz) == 3, "Cascade outgoing column must yield 3 non-T rows")
                    kind = "P3b_4_bypass"
                    add_seeds = list(xyz) + [b1]
                    k_mid = closure(cols, k_cur | set(add_seeds))
                    check(len(k_mid) - len(k_cur) >= 6, "Priority 3b gain delta_1 >= 6 failed")
                    if branch_stats is not None:
                        branch_stats["P3b_4_bypass"] = branch_stats.get("P3b_4_bypass", 0) + 1

        delta_1 = len(k_mid) - len(k_cur)
        seeds.extend(add_seeds)
        traj_steps: list[tuple[set[int], set[int], set[int]]] = [(k_cur, set(add_seeds), k_mid)]
        k_next = set(k_mid)
        t_tail = 0
        while len(k_next) < k and has_one_ge_two_step(cols, k, k_next) == 1:
            rem = [u for u in range(k) if u not in k_next]
            best = max(((len(closure(cols, k_next | {u})) - len(k_next), -u) for u in rem))
            check(best[0] >= 2, "Expected (1, >=2) step in epoch tail")
            u_pick = -best[1]
            seeds.append(u_pick)
            k_after = closure(cols, k_next | {u_pick})
            traj_steps.append((set(k_next), {u_pick}, set(k_after)))
            k_next = k_after
            t_tail += 1
            if branch_stats is not None:
                branch_stats["step_1_ge_2"] = branch_stats.get("step_1_ge_2", 0) + 1

        dr = len(add_seeds) + t_tail
        du = len(k_next) - len(k_cur)
        act_end = active_columns(cols, k_next)
        check(act_end <= act_start, "C_act monotonicity violated")
        killed_cids = act_start - act_end
        dk = len(killed_cids)
        d3 = len(killed_cids & c3_cids)
        check(dk <= (4 * du) // 3, f"|D_killed|={dk} > floor(4*{du}/3)")

        # Verify Lemma 1(1) (Epoch Locality Principle) on every step along the epoch trajectory!
        h_edges = [frozenset(r for r in cols[cid] if r not in k_cur) for cid in killed_cids]
        check(all(len(e) in (3, 4) for e in h_edges), "Lemma 1(1): killed edges must have size 3 or 4")
        for st_before, step_seeds, st_after in traj_steps:
            for cid in dead_start:
                check(simulate_circle_stateless(cols[cid], st_before) is None, "Lemma 1(1): C_dead(K) column fired")
                check(simulate_circle_stateless(cols[cid], st_after) is None, "Lemma 1(1): C_dead(K) column fired")
            for cid in act_end:
                check(simulate_circle_stateless(cols[cid], st_before) is None, "Lemma 1(1): C_act(K_next) column fired")
                check(simulate_circle_stateless(cols[cid], st_after) is None, "Lemma 1(1): C_act(K_next) column fired")
            b_in = (st_before - k_cur) | step_seeds
            check(
                k_cur | hyperedge_closure(b_in, h_edges) == st_after,
                "Lemma 1(1): trajectory step did not match 1-unknown hyperedge closure on D_killed",
            )

        # Verify Lemma 1(2), Lemma 1(3), and Lemma 1(4) kill ceilings:
        if kind.startswith("P2_"):
            if t_tail == 0 and du == 3:
                check(dk <= 2, f"Priority 2 t=0 violated: dk={dk}")
            elif t_tail == 1 and du == 5:
                check(dk <= 5, f"Priority 2 Delta=5 violated: dk={dk}")
            if t_tail >= 1 and du == 3 + 2 * t_tail:
                check(d3 <= 3 * t_tail + 1, f"Lemma 1(2) d_3 bound violated: d3={d3} > {3*t_tail+1}")
                check(dk <= (11 * t_tail + 13) // 4, f"Lemma 1(2) dk bound violated: dk={dk}")
        if kind in ("P3a_3_ge_5", "P3b_4_bypass"):
            check(d3 % 3 == 0 and d3 <= 3 * (du // 3), f"Lemma 1(3) d_3 bound violated: d3={d3}, du={du}")
            check(dk <= du + (3 * (du // 3)) // 4, f"Lemma 1(3a) dk bound violated: dk={dk}, du={du}")
        if kind == "P3b_4_bypass":
            check(dk <= 3 + (4 * (du - 3)) // 3, f"Priority 3b 4Delta/3 bound violated: dk={dk}, du={du}")
            check(
                dk <= du + (3 * ((du - 3) // 3) + 3) // 4,
                f"Lemma 1(3b) W-flag bound violated: dk={dk}, du={du}",
            )
            if delta_1 == 6 and du == 6 + 2 * t_tail:
                if t_tail == 0:
                    check(dk == 4, f"Priority 3b t=0 violated: dk={dk}")
                elif t_tail == 1:
                    check(dk <= 7, f"Priority 3b t=1 violated: dk={dk}")
                elif t_tail == 2:
                    check(dk <= 10, f"Lemma 1(4) t=2 Delta=10 violated: dk={dk}")
                elif t_tail == 3:
                    check(dk <= 13, f"Lemma 1(4) t=3 Delta=12 violated: dk={dk}")
                elif t_tail == 4:
                    check(dk <= 16, f"Lemma 1(4) t=4 Delta=14 violated: dk={dk}")

        phi4_end = 4 * (k - len(k_next)) - len(act_end)
        dphi4 = phi4_start - phi4_end
        check(
            dphi4 >= 5 * dr,
            f"Theorem 1 violated: kind={kind}, dr={dr}, du={du}, dk={dk}, dPhi_4={dphi4} < {5*dr}",
        )
        k_cur = k_next

    check(len(k_cur) == k and closure(cols, set(seeds)) == set(range(k)), "Returned seeds did not close V")
    if k >= 2:
        check(len(seeds) <= (3 * k + 1) // 5, f"Theorem 1 bound failed: |S|={len(seeds)} > {(3*k+1)//5} on k={k}")
    return seeds


# ---------------------------------------------------------------------------
# 3. Suite 1: Exhaustive finite hypergraph cases & Theorem 1 test families
# ---------------------------------------------------------------------------

def verify_lemma1_exhaustive_finite_cases() -> None:
    # (a) Lemma 1(2): Priority 2 minimum-gain at (t=2, Delta=7) -> dk <= 8, and (t=3, Delta=9) -> dk <= 11.
    # Exhaustively verify that any hypergraph on S = T u P_1 u ... u P_t with no (1,>=2) or (2,>=4) step at K
    # and closed intermediate sets K_1 = T, K_{j+1} = K_j u P_j satisfies d_3 <= 3*t + 1 and |H| <= floor((11*t+13)/4).
    for t_val, max_d3_exp, max_dk_exp in ((2, 7, 8), (3, 10, 11)):
        delta = 3 + 2 * t_val
        t_set = frozenset((0, 1, 2))
        pairs = [(3 + 2 * j, 4 + 2 * j) for j in range(t_val)]
        # By closedness of K_j and absence of (2,>=4) at K, each P_j can pair with at most ONE x_j in K_j (mult <= 3).
        # Enumerate all choices of (x_1, ..., x_t) up to symmetry of T = {0, 1, 2} and multiplicities (s_3(T), m_1..m_t):
        x_choices = [[0]]  # WLOG x_1 = 0 in T
        for j in range(1, t_val):
            x_choices.append(list(range(3 + 2 * j)))
        for xs in itertools.product(*x_choices):
            for mults in itertools.product(range(4), repeat=1 + t_val):
                s3_t = mults[0]
                if s3_t == 0:
                    continue
                deg = [0] * delta
                for v in t_set:
                    deg[v] += s3_t
                ok = True
                for j, xj in enumerate(xs):
                    mj = mults[j + 1]
                    u_j, v_j = pairs[j]
                    for v in (xj, u_j, v_j):
                        deg[v] += mj
                        if deg[v] > 4:
                            ok = False
                            break
                    if not ok:
                        break
                if not ok:
                    continue
                d3_here = sum(mults)
                rem_flags = 4 * delta - 3 * d3_here
                max_d4_here = rem_flags // 4
                check(d3_here <= max_d3_exp, f"Lemma 1(2) exhaustive d3 failed at t={t_val}: {d3_here}")
                check(d3_here + max_d4_here <= max_dk_exp, f"Lemma 1(2) exhaustive dk failed at t={t_val}")

    # (b1) Lemma 1(4): Priority 3b (delta_1 = 6) at (t = 2, Delta = 10), ruling out |D_killed| = 11.
    t0 = {0, 1, 2}
    k1 = {0, 1, 2, 3, 4, 5}
    ea = frozenset({0, 3, 4, 5})

    # q = 2 canonical check ({3,6,7}, {4,8,9}):
    s1_q2, s2_q2 = frozenset({3, 6, 7}), frozenset({4, 8, 9})
    hits_d10 = 0
    for c_star in itertools.combinations(range(10), 4):
        cs = frozenset(c_star)
        if 0 in cs or 3 in cs or 4 in cs:
            continue
        if len(cs & t0) > 1 or len(cs & s1_q2) > 1 or len(cs & s2_q2) > 1:
            continue
        if cs <= k1 or len(cs - k1) == 1:
            continue
        edges = [frozenset(t0)] * 3 + [s1_q2] * 3 + [s2_q2] * 3 + [ea, cs]
        gains = [len(hyperedge_closure(k1 | {u}, edges)) - 6 for u in range(6, 10)]
        if max(gains) == 2:
            hits_d10 += 1
    # q = 1 canonical check ({3,6,7} and {6,7,8}):
    for s1 in (frozenset({3, 6, 7}), frozenset({6, 7, 8})):
        rem_cap = [4] * 10
        for v in t0:
            rem_cap[v] -= 3
        for v in s1:
            rem_cap[v] -= 3
        for v in ea:
            rem_cap[v] -= 1
        cand_q = [
            frozenset(q)
            for q in itertools.combinations(range(10), 4)
            if 0 not in q
            and len(set(q) & t0) <= 1
            and len(set(q) & s1) <= 1
            and not (set(q) <= k1)
            and len(set(q) - k1) != 1
            and all(rem_cap[v] >= 1 for v in q)
        ]
        for qs in itertools.combinations_with_replacement(cand_q, 4):
            rc = list(rem_cap)
            valid_deg = True
            for q in qs:
                for v in q:
                    rc[v] -= 1
                    if rc[v] < 0:
                        valid_deg = False
                        break
                if not valid_deg:
                    break
            if not valid_deg:
                continue
            edges = [frozenset(t0)] * 3 + [s1] * 3 + [ea, *qs]
            if any(len(hyperedge_closure({u}, edges)) >= 2 for u in range(10)):
                continue
            if any(len(hyperedge_closure({u, v}, edges)) >= 4 for u, v in itertools.combinations(range(10), 2)):
                continue
            if any(
                len(hyperedge_closure(set(sub), edges)) >= 5
                for c4 in (ea, *qs)
                for sub in itertools.combinations(c4, 3)
            ):
                continue
            if hyperedge_closure({1, 3, 4, 5}, edges) != k1:
                continue
            gains1 = [len(hyperedge_closure(k1 | {u}, edges)) - 6 for u in range(6, 10)]
            if max(gains1) == 2:
                hits_d10 += 1
    check(hits_d10 == 0, f"Lemma 1(4) Delta=10 exhaustive check found {hits_d10} hits at |D_killed|=11")

    # (b2) Lemma 1(4): Priority 3b (delta_1 = 6) at (t = 3, Delta = 12), ruling out |D_killed| = 14.
    hits_d12 = 0
    # q = 3 canonical ({3,6,7}, {4,8,9}, {5,10,11} + 1 extra C_4 col):
    t1_3, t2_3, t3_3 = frozenset({3, 6, 7}), frozenset({4, 8, 9}), frozenset({5, 10, 11})
    for q_star in itertools.combinations(range(12), 4):
        qs_set = frozenset(q_star)
        if any(v in qs_set for v in (0, 3, 4, 5)):
            continue
        if any(len(qs_set & tr_s) > 1 for tr_s in (t0, t1_3, t2_3, t3_3)):
            continue
        if qs_set <= k1 or len(qs_set - k1) == 1:
            continue
        edges = [frozenset(t0)] * 3 + [t1_3] * 3 + [t2_3] * 3 + [t3_3] * 3 + [ea, qs_set]
        g1 = [len(hyperedge_closure(k1 | {u}, edges)) - 6 for u in range(6, 12)]
        if max(g1) != 2:
            continue
        for u1 in range(6, 12):
            k2 = hyperedge_closure(k1 | {u1}, edges)
            if len(k2) == 8:
                g2 = [len(hyperedge_closure(k2 | {u2}, edges)) - 8 for u2 in range(6, 12) if u2 not in k2]
                if g2 and max(g2) == 2:
                    hits_d12 += 1
    # q = 2 canonical ({3,6,7},{4,8,9}), ({3,6,7},{8,9,10}), ({6,7,8},{9,10,11}):
    for s1, s2 in (
        (frozenset({3, 6, 7}), frozenset({4, 8, 9})),
        (frozenset({3, 6, 7}), frozenset({8, 9, 10})),
        (frozenset({6, 7, 8}), frozenset({9, 10, 11})),
    ):
        rem_cap = [4] * 12
        for v in t0:
            rem_cap[v] -= 3
        for v in s1 | s2:
            rem_cap[v] -= 3
        for v in ea:
            rem_cap[v] -= 1
        cand_q = [
            frozenset(q)
            for q in itertools.combinations(range(12), 4)
            if 0 not in q
            and len(set(q) & t0) <= 1
            and len(set(q) & s1) <= 1
            and len(set(q) & s2) <= 1
            and not (set(q) <= k1)
            and len(set(q) - k1) != 1
            and all(rem_cap[v] >= 1 for v in q)
        ]
        for qs in itertools.combinations_with_replacement(cand_q, 4):
            rc = list(rem_cap)
            valid_deg = True
            for q in qs:
                for v in q:
                    rc[v] -= 1
                    if rc[v] < 0:
                        valid_deg = False
                        break
                if not valid_deg:
                    break
            if not valid_deg:
                continue
            edges = [frozenset(t0)] * 3 + [s1] * 3 + [s2] * 3 + [ea, *qs]
            if any(len(hyperedge_closure({u}, edges)) >= 2 for u in range(12)):
                continue
            if any(len(hyperedge_closure({u, v}, edges)) >= 4 for u, v in itertools.combinations(range(12), 2)):
                continue
            if any(
                len(hyperedge_closure(set(sub), edges)) >= 5
                for c4 in (ea, *qs)
                for sub in itertools.combinations(c4, 3)
            ):
                continue
            if hyperedge_closure({1, 3, 4, 5}, edges) != k1:
                continue
            g1 = [len(hyperedge_closure(k1 | {u}, edges)) - 6 for u in range(6, 12)]
            if max(g1) == 2:
                hits_d12 += 1
    check(hits_d12 == 0, f"Lemma 1(4) Delta=12 exhaustive check found {hits_d12} hits at |D_killed|=14")

    # (b3) Lemma 1(4): Priority 3b (delta_1 = 6) at (t = 4, Delta = 14), all 6,552 degree-saturated placements.
    configs_d14 = [
        (({3, 6, 7}, {4, 8, 9}, {5, 10, 11}), (12, 13)),
        (({3, 6, 7}, {4, 8, 9}, {10, 11, 12}), (5, 13)),
        (({3, 6, 7}, {8, 9, 10}, {11, 12, 13}), (4, 5)),
    ]
    total_d14_checked = 0
    hits_d14 = 0
    for (t1, t2, t3), (r1, r2) in configs_d14:
        s1, s2, s3 = frozenset(t1), frozenset(t2), frozenset(t3)

        def valid_r_cols(r_row: int) -> list[set[int]]:
            if r_row in (3, 4, 5):
                return [{0, *sub} for sub in itertools.combinations((1, 2, 3, 4), 3)]
            return [{1, 2, 3, 4}]

        def assign_triple(ti: list[int]) -> list[list[tuple[int, int]]]:
            free = [v for v in ti if v not in (3, 4, 5)]
            return [list(zip(free, c_tup)) for c_tup in itertools.permutations((1, 2, 3, 4), len(free))]

        for c_r1 in valid_r_cols(r1):
            for c_r2 in valid_r_cols(r2):
                cap = [0, 3, 3, 4, 4]
                cols_w = [{3, 4, 5}, set(), set(), set(), set()]
                for cid in c_r1:
                    if cid > 0:
                        cap[cid] -= 1
                        cols_w[cid].add(r1)
                for cid in c_r2:
                    if cid > 0:
                        cap[cid] -= 1
                        cols_w[cid].add(r2)
                if any(x < 0 for x in cap):
                    continue
                for a1 in assign_triple(sorted(t1)):
                    for a2 in assign_triple(sorted(t2)):
                        cap12 = list(cap)
                        for _, cid in a1 + a2:
                            cap12[cid] -= 1
                        if any(x < 0 for x in cap12):
                            continue
                        for a3 in assign_triple(sorted(t3)):
                            cap123 = list(cap12)
                            for _, cid in a3:
                                cap123[cid] -= 1
                            if any(x != 0 for x in cap123):
                                continue
                            total_d14_checked += 1
                            cw = [set(s) for s in cols_w]
                            for v, cid in a1 + a2 + a3:
                                cw[cid].add(v)
                            eb = frozenset({1} | cw[1])
                            ec = frozenset({2} | cw[2])
                            q1 = frozenset(cw[3])
                            q2 = frozenset(cw[4])
                            if any(len(e - k1) == 1 or e <= k1 for e in (eb, ec, q1, q2)):
                                continue
                            edges = [frozenset(t0)] * 3 + [s1] * 3 + [s2] * 3 + [s3] * 3 + [ea, eb, ec, q1, q2]
                            if any(len(hyperedge_closure({u}, edges)) >= 2 for u in range(14)):
                                continue
                            if any(
                                len(hyperedge_closure({u, v}, edges)) >= 4
                                for u, v in itertools.combinations(range(14), 2)
                            ):
                                continue
                            if any(
                                len(hyperedge_closure(set(sub), edges)) >= 5
                                for c4 in (ea, eb, ec, q1, q2)
                                for sub in itertools.combinations(c4, 3)
                            ):
                                continue
                            if hyperedge_closure({1, 3, 4, 5}, edges) != k1:
                                continue

                            def can_take_4_steps(k_state: set[int], steps_left: int, ed_list=edges) -> bool:
                                if steps_left == 0:
                                    return len(k_state) == 14
                                rem = [u for u in range(6, 14) if u not in k_state]
                                gains = [(len(hyperedge_closure(k_state | {u}, ed_list)) - len(k_state), u) for u in rem]
                                if max(g for g, _ in gains) != 2:
                                    return False
                                return any(
                                    can_take_4_steps(hyperedge_closure(k_state | {u}, ed_list), steps_left - 1, ed_list)
                                    for g, u in gains
                                    if g == 2
                                )

                            if can_take_4_steps(k1, 4):
                                hits_d14 += 1
    check(total_d14_checked == 6552, f"Expected 6552 degree-saturated placements at Delta=14, got {total_d14_checked}")
    check(hits_d14 == 0, f"Lemma 1(4) Delta=14 exhaustive check found {hits_d14} hits at |D_killed|=17")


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


def build_single_cascade_f2_q(ell: int) -> tuple[list[tuple[int, ...]], int]:
    rng = random.Random(2026)
    bp = {b: [] for b in range(12)}
    wp = {b: [] for b in range(12)}
    for r in range(36):
        cap = 1 if r in (2, 5, 20, 23) else 2
        bp[r // 3].extend([r] * cap)
        wp[r // 3].extend([r] * cap)
    c3_t = []
    for b in range(12):
        x, y, z = 3 * b, 3 * b + 1, 3 * b + 2
        if b < 6:
            c3_t.append(("B", b, x, y, z))
            bp[b].remove(y)
            wp[b].remove(x)
            wp[b].remove(z)
        else:
            c3_t.append(("W", b - 6, x, y, z))
            bp[b].remove(x)
            bp[b].remove(y)
            wp[b].remove(z)
    c4_sink = None
    for _ in range(400):
        bc = {b: list(v) for b, v in bp.items()}
        wc = {b: list(v) for b, v in wp.items()}
        for b in range(12):
            rng.shuffle(bc[b])
            rng.shuffle(wc[b])
        c4 = []
        ok = True
        for _s in range(25):
            ba = sorted([b for b in range(12) if bc[b]], key=lambda b: len(bc[b]), reverse=True)
            if len(ba) < 2:
                ok = False
                break
            b1 = ba[0]
            b2 = rng.choice([b for b in ba[1:] if len(bc[b]) == len(bc[ba[1]])])
            wa = sorted([b for b in range(12) if wc[b] and b not in (b1, b2)], key=lambda b: len(wc[b]), reverse=True)
            if len(wa) < 2:
                ok = False
                break
            w1 = wa[0]
            w2 = rng.choice([b for b in wa[1:] if len(wc[b]) == len(wc[wa[1]])])
            c4.append((bc[b1].pop(), wc[w1].pop(), bc[b2].pop(), wc[w2].pop()))
        if not ok:
            continue
        cols0 = [(0, 1), (1, 2), (2, 3), (3, 4)]
        b_in, w_in = [0, 1, 2, 3, 4, 4], [0, 0, 1, 2, 3, 4]
        for kind, idx, x, y, z in c3_t:
            cols0.append((b_in[idx], x + 5, y + 5, z + 5) if kind == "B" else (x + 5, w_in[idx], y + 5, z + 5))
        cols0.extend((u + 5, v + 5, w + 5, q + 5) for u, v, w, q in c4)
        dm0 = make_d_matrix(cols0, 41)
        if rank_f2(dm0, 41, 41) == 40 and rank_q(dm0, 41, 41) == 40:
            c4_sink = c4
            break
    check(c4_sink is not None, "Failed single-cascade builder")
    k = 41 + 3 * ell
    cols: list[tuple[int, ...]] = [(0, 1), (1, 2), (2, 3), (3, 4)]
    cur_b = [3, 4, 4]
    for i in range(ell):
        a, b, c = 41 + 3 * i, 42 + 3 * i, 43 + 3 * i
        cols.extend([(cur_b[0], b, a, c), (cur_b[1], a, b, c), (cur_b[2], a, c, b)])
        cur_b = [a, b, c]
    b_fin, w_fin = [0, 1, 2, cur_b[0], cur_b[1], cur_b[2]], [0, 0, 1, 2, 3, 4]
    for kind, idx, x, y, z in c3_t:
        cols.append((b_fin[idx], x + 5, y + 5, z + 5) if kind == "B" else (x + 5, w_fin[idx], y + 5, z + 5))
    cols.extend((u + 5, v + 5, w + 5, q + 5) for u, v, w, q in c4_sink)  # type: ignore[union-attr]
    return cols, k


def build_two_cascade_barrier(ell: int, force_p3a: bool = False) -> tuple[list[tuple[int, ...]], int]:
    rng = random.Random(9001)
    bp = {b: [] for b in range(6)}
    wp = {b: [] for b in range(6)}
    for r in range(18):
        cap = 1 if r == 17 else 2
        bp[r // 3].extend([r] * cap)
        wp[r // 3].extend([r] * cap)
    c3_temp = []
    for b in range(6):
        x, y, z = 3 * b, 3 * b + 1, 3 * b + 2
        if b < 3:
            c3_temp.append(("B", b, x, y, z))
            bp[b].remove(y)
            wp[b].remove(x)
            wp[b].remove(z)
        else:
            c3_temp.append(("W", b - 3, x, y, z))
            bp[b].remove(x)
            bp[b].remove(y)
            wp[b].remove(z)

    if force_p3a:
        check(ell == 1, "force_p3a requires ell == 1")
        bp2 = {b: [] for b in range(6)}
        wp2 = {b: [] for b in range(6)}
        for r in range(18):
            cap = 1 if r == 17 else 2
            bp2[r // 3].extend([r] * cap)
            wp2[r // 3].extend([r] * cap)
        c3_alt = [
            ("B", 0, 0, 1, 3),
            ("B", 1, 1, 3, 0),
            ("B", 2, 6, 7, 8),
            ("W", 0, 9, 10, 11),
            ("W", 1, 12, 13, 14),
            ("W", 2, 15, 16, 17),
        ]
        for kind, _idx, x, y, z in c3_alt:
            if kind == "B":
                bp2[y // 3].remove(y)
                wp2[x // 3].remove(x)
                wp2[z // 3].remove(z)
            else:
                bp2[x // 3].remove(x)
                bp2[y // 3].remove(y)
                wp2[z // 3].remove(z)
        for _ in range(500):
            bc = {b: list(v) for b, v in bp2.items()}
            wc = {b: list(v) for b, v in wp2.items()}
            for b in range(6):
                rng.shuffle(bc[b])
                rng.shuffle(wc[b])
            c4 = []
            ok = True
            for _s in range(13):
                ba = sorted([b for b in range(6) if bc[b]], key=lambda b: len(bc[b]), reverse=True)
                if len(ba) < 2:
                    ok = False
                    break
                b1 = ba[0]
                b2 = rng.choice([b for b in ba[1:] if len(bc[b]) == len(bc[ba[1]])])
                wa = sorted([b for b in range(6) if wc[b] and b not in (b1, b2)], key=lambda b: len(wc[b]), reverse=True)
                if len(wa) < 2:
                    ok = False
                    break
                w1 = wa[0]
                w2 = rng.choice([b for b in wa[1:] if len(wc[b]) == len(wc[wa[1]])])
                c4.append((bc[b1].pop(), wc[w1].pop(), bc[b2].pop(), wc[w2].pop()))
            if not ok:
                continue
            cols: list[tuple[int, ...]] = [(0, 1)]
            a, b, c = 20, 21, 22
            cols.extend([(0, b, a, c), (1, a, b, c), (1, a, c, b)])
            d, e, f = 23, 24, 25
            cols.extend([(e, 0, f, d), (d, 0, f, e), (d, 1, e, f)])
            cur_b, cur_w = [a, b, c], [d, e, f]
            for kind, idx, x, y, z in c3_alt:
                cols.append((cur_b[idx], x + 2, y + 2, z + 2) if kind == "B" else (x + 2, cur_w[idx], y + 2, z + 2))
            cols.extend((u + 2, v + 2, w + 2, q + 2) for u, v, w, q in c4)
            if rank_q(make_d_matrix(cols, 26), 26, 26) == 25:
                return cols, 26
        raise RuntimeError("Failed force_p3a builder")

    c4_found = None
    for _ in range(500):
        bc = {b: list(v) for b, v in bp.items()}
        wc = {b: list(v) for b, v in wp.items()}
        for b in range(6):
            rng.shuffle(bc[b])
            rng.shuffle(wc[b])
        c4 = []
        ok = True
        for _s in range(13):
            ba = sorted([b for b in range(6) if bc[b]], key=lambda b: len(bc[b]), reverse=True)
            if len(ba) < 2:
                ok = False
                break
            b1 = ba[0]
            b2 = rng.choice([b for b in ba[1:] if len(bc[b]) == len(bc[ba[1]])])
            wa = sorted([b for b in range(6) if wc[b] and b not in (b1, b2)], key=lambda b: len(wc[b]), reverse=True)
            if len(wa) < 2:
                ok = False
                break
            w1 = wa[0]
            w2 = rng.choice([b for b in wa[1:] if len(wc[b]) == len(wc[wa[1]])])
            c4.append((bc[b1].pop(), wc[w1].pop(), bc[b2].pop(), wc[w2].pop()))
        if not ok:
            continue
        cols0 = [(0, 1)]
        b_in, w_in = [0, 1, 1], [0, 0, 1]
        for kind, idx, x, y, z in c3_temp:
            cols0.append((b_in[idx], x + 2, y + 2, z + 2) if kind == "B" else (x + 2, w_in[idx], y + 2, z + 2))
        cols0.extend((u + 2, v + 2, w + 2, q + 2) for u, v, w, q in c4)
        if rank_q(make_d_matrix(cols0, 20), 20, 20) == 19:
            c4_found = c4
            break
    check(c4_found is not None, "Failed two-cascade builder")
    k = 20 + 6 * ell
    cols = [(0, 1)]
    cur_b, cur_w = [0, 1, 1], [0, 0, 1]
    for i in range(ell):
        a, b, c = 20 + 6 * i, 21 + 6 * i, 22 + 6 * i
        cols.extend([(cur_b[0], b, a, c), (cur_b[1], a, b, c), (cur_b[2], a, c, b)])
        cur_b = [a, b, c]
        d, e, f = 23 + 6 * i, 24 + 6 * i, 25 + 6 * i
        cols.extend([(e, cur_w[0], f, d), (d, cur_w[1], f, e), (d, cur_w[2], e, f)])
        cur_w = [d, e, f]
    for kind, idx, x, y, z in c3_temp:
        cols.append((cur_b[idx], x + 2, y + 2, z + 2) if kind == "B" else (x + 2, cur_w[idx], y + 2, z + 2))
    cols.extend((u + 2, v + 2, w + 2, q + 2) for u, v, w, q in c4_found)  # type: ignore[union-attr]
    return cols, k


def build_eight_cascade_ring(ell: int) -> tuple[list[tuple[int, ...]], int]:
    rng = random.Random(2027)
    bp = {b: [] for b in range(12)}
    wp = {b: [] for b in range(12)}
    for r in range(36):
        cap = 1 if r in (2, 5, 20, 23) else 2
        bp[r // 3].extend([r] * cap)
        wp[r // 3].extend([r] * cap)
    c3_t = []
    for b in range(12):
        x, y, z = 3 * b, 3 * b + 1, 3 * b + 2
        if b < 6:
            c3_t.append(("B", b, x, y, z))
            bp[b].remove(y)
            wp[b].remove(x)
            wp[b].remove(z)
        else:
            c3_t.append(("W", b - 6, x, y, z))
            bp[b].remove(x)
            bp[b].remove(y)
            wp[b].remove(z)
    c4_pair = None
    for _ in range(100):
        cands = []
        ok = True
        for _s in range(2):
            bc = {b: list(v) for b, v in bp.items()}
            wc = {b: list(v) for b, v in wp.items()}
            for b in range(12):
                rng.shuffle(bc[b])
                rng.shuffle(wc[b])
            ct = []
            for _j in range(25):
                ba = sorted([b for b in range(12) if bc[b]], key=lambda b: len(bc[b]), reverse=True)
                if len(ba) < 2:
                    ok = False
                    break
                b1 = ba[0]
                b2 = rng.choice([b for b in ba[1:] if len(bc[b]) == len(bc[ba[1]])])
                wa = sorted([b for b in range(12) if wc[b] and b not in (b1, b2)], key=lambda b: len(wc[b]), reverse=True)
                if len(wa) < 2:
                    ok = False
                    break
                w1 = wa[0]
                w2 = rng.choice([b for b in wa[1:] if len(wc[b]) == len(wc[wa[1]])])
                ct.append((bc[b1].pop(), wc[w1].pop(), bc[b2].pop(), wc[w2].pop()))
            cands.append(ct)
        if not ok:
            continue
        cols0 = [(0, 1), (1, 2), (2, 3), (3, 4), (5, 6), (6, 7), (7, 8), (8, 9)]
        for off, bl, wl, ct in [
            (10, [0, 1, 2, 5, 6, 7], [0, 0, 1, 2, 3, 4], cands[0]),
            (46, [3, 4, 4, 8, 9, 9], [5, 5, 6, 7, 8, 9], cands[1]),
        ]:
            for kind, idx, x, y, z in c3_t:
                cols0.append((bl[idx], x + off, y + off, z + off) if kind == "B" else (x + off, wl[idx], y + off, z + off))
            for a, b, c, d in ct:
                cols0.append((a + off, b + off, c + off, d + off))
        if rank_q(make_d_matrix(cols0, 82), 82, 82) == 81:
            c4_pair = cands
            break
    check(c4_pair is not None, "Failed eight-cascade builder")
    k = 82 + 24 * ell
    cols: list[tuple[int, ...]] = [(0, 1), (1, 2), (2, 3), (3, 4), (5, 6), (6, 7), (7, 8), (8, 9)]
    nxt = 82

    def run_b(init_tr: list[int]) -> list[int]:
        nonlocal nxt
        cur = list(init_tr)
        for _ in range(ell):
            a, b, c = nxt, nxt + 1, nxt + 2
            nxt += 3
            cols.extend([(cur[0], b, a, c), (cur[1], a, b, c), (cur[2], a, c, b)])
            cur = [a, b, c]
        return cur

    def run_w(init_tr: list[int]) -> list[int]:
        nonlocal nxt
        cur = list(init_tr)
        for _ in range(ell):
            a, b, c = nxt, nxt + 1, nxt + 2
            nxt += 3
            cols.extend([(b, cur[0], c, a), (a, cur[1], c, b), (a, cur[2], b, c)])
            cur = [a, b, c]
        return cur

    b_a = run_b([0, 1, 2]) + run_b([5, 6, 7])
    w_a = run_w([0, 0, 1]) + run_w([2, 3, 4])
    b_b = run_b([3, 4, 4]) + run_b([8, 9, 9])
    w_b = run_w([5, 5, 6]) + run_w([7, 8, 9])
    for off, bl, wl, ct in [(10, b_a, w_a, c4_pair[0]), (46, b_b, w_b, c4_pair[1])]:  # type: ignore[index]
        for kind, idx, x, y, z in c3_t:
            cols.append((bl[idx], x + off, y + off, z + off) if kind == "B" else (x + off, wl[idx], y + off, z + off))
        for a, b, c, d in ct:
            cols.append((a + off, b + off, c + off, d + off))
    return cols, k


def build_remark1_k18_witness() -> tuple[list[tuple[int, ...]], int]:
    k = 18
    fixed: list[tuple[int, ...]] = [
        (0, 9),
        (0, 10),
        (0, 2, 1, 3),
        (9, 1, 2, 3),
        (10, 1, 3, 2),
        (1, 4, 5, 6),
        (2, 4, 7, 8),
        (3, 7, 4, 8),
        (4, 5, 8, 7),
        (7, 5, 8, 6),
    ]
    bc, wc = [0] * k, [0] * k
    for c in fixed:
        for i, r in enumerate(c):
            (bc if i % 2 == 0 else wc)[r] += 1
    rem_b, rem_w = [], []
    for r in range(k):
        rem_b.extend([r] * (2 - bc[r]))
        rem_w.extend([r] * (2 - wc[r]))
    rng = random.Random(202603)
    for _ in range(400):
        bp = list(rem_b)
        wp = list(rem_w)
        rng.shuffle(bp)
        rng.shuffle(wp)
        extra = []
        ok = True
        for i in range(8):
            col = (bp[2 * i], wp[2 * i], bp[2 * i + 1], wp[2 * i + 1])
            u_slots = [r for r in col if r not in (0, 9, 10)]
            if len(u_slots) not in (3, 4) or len(set(u_slots)) != len(u_slots) or len(set(col)) != 4:
                ok = False
                break
            extra.append(col)
        if not ok:
            continue
        cols = fixed + extra
        if closure(cols, {0}) != {0, 9, 10}:
            continue
        if has_one_ge_two_step(cols, k, {0, 9, 10}) != 0:
            continue
        if rank_q(make_d_matrix(cols, k), k, k) == k - 1:
            return cols, k
    raise RuntimeError("Failed to construct k=18 witness")


def verify_suite1_phi4_and_three_fifths_bound() -> dict[str, int]:
    verify_lemma1_exhaustive_finite_cases()

    branch_stats: dict[str, int] = {}

    # (a) Exact equality at k = 5 (K_5 circulant: r_min = 3 = floor((3*5 + 1)/5))
    k5_cols = [(i, (i + 2) % 5, (i + 1) % 5, (i + 3) % 5) for i in range(5)]
    check(rank_q(make_d_matrix(k5_cols, 5), 5, 5) == 4, "K_5 circulant rank_Q mismatch")
    check(exact_min_seeds(k5_cols, 5) == 3, "K_5 circulant r_min != 3")
    for rt in range(5):
        s_k5 = enhanced_cascade_bypass_bootstrap_phi4(k5_cols, 5, root=rt, branch_stats=branch_stats)
        check(len(s_k5) == 3 == (3 * 5 + 1) // 5, "K_5 circulant failed exact 3/5 equality")

    # (b) Pair-chain barriers D^(n) (n = 0..8, k = 7..23; exact equality at k = 7, 9, 11: 4, 5, 6)
    for n in range(9):
        cols_dn, k_dn = build_pair_chain_barrier(n)
        s_dn = enhanced_cascade_bypass_bootstrap_phi4(cols_dn, k_dn, root=0, branch_stats=branch_stats)
        if n in (0, 1, 2):
            r_opt = exact_min_seeds(cols_dn, k_dn)
            check(
                len(s_dn) == r_opt == n + 4 == (3 * k_dn + 1) // 5,
                f"Expected exact equality on D^({n}) (k={k_dn})",
            )

    # (c) Cascade barrier families + Remark 1 k = 18 witness + k = 1 base case
    enhanced_cascade_bypass_bootstrap_phi4([(0, 0)], 1, root=0, branch_stats=branch_stats)
    for ell in (0, 1, 2, 3):
        c_sc, k_sc = build_single_cascade_f2_q(ell)
        enhanced_cascade_bypass_bootstrap_phi4(c_sc, k_sc, root=0, branch_stats=branch_stats)
    for ell in (0, 1, 2, 3):
        c_tc, k_tc = build_two_cascade_barrier(ell, force_p3a=False)
        enhanced_cascade_bypass_bootstrap_phi4(c_tc, k_tc, root=0, branch_stats=branch_stats)
    c_p3a, k_p3a = build_two_cascade_barrier(1, force_p3a=True)
    enhanced_cascade_bypass_bootstrap_phi4(c_p3a, k_p3a, root=0, branch_stats=branch_stats)
    for ell in (0, 1, 2):
        c_ec, k_ec = build_eight_cascade_ring(ell)
        enhanced_cascade_bypass_bootstrap_phi4(c_ec, k_ec, root=0, branch_stats=branch_stats)
    c_r1, k_r1 = build_remark1_k18_witness()
    for rt in (0, 1, 4, 7):
        enhanced_cascade_bypass_bootstrap_phi4(c_r1, k_r1, root=rt, branch_stats=branch_stats)

    # (d) 560+ randomized mixed 2/4-flag and 4-regular QHS^3 incidence systems across k = 2..24
    rng = random.Random(31415926)
    tested = 0
    for k in range(2, 25):
        got = 0
        for trial in range(150):
            h = [2] * k
            if trial % 2 == 0 and k >= 3:
                for _ in range(rng.randint(1, max(1, k // 2))):
                    h[rng.randrange(k)] = 1
            s_pairs = sum(h)
            g = [2] * (s_pairs - k) + [1] * (2 * k - s_pairs)
            rng.shuffle(g)
            bp, wp = [], []
            for r in range(k):
                bp.extend([r] * h[r])
                wp.extend([r] * h[r])
            rng.shuffle(bp)
            rng.shuffle(wp)
            cols = []
            bi = wi = 0
            for glen in g:
                if glen == 1:
                    cols.append((bp[bi], wp[wi]))
                    bi += 1
                    wi += 1
                else:
                    cols.append((bp[bi], wp[wi], bp[bi + 1], wp[wi + 1]))
                    bi += 2
                    wi += 2
            if rank_q(make_d_matrix(cols, k), k, k) != k - 1:
                continue
            for rt in (0, k - 1):
                enhanced_cascade_bypass_bootstrap_phi4(cols, k, root=rt, branch_stats=branch_stats)
            got += 1
            tested += 1
            if got >= 25:
                break
    check(tested >= 560, f"Expected >= 560 random QHS^3 systems, got {tested}")
    for b_key in ("step_1_ge_2", "P1_2_ge_4", "P2_2_3_non_cascade", "P3a_3_ge_5", "P3b_4_bypass"):
        check(branch_stats.get(b_key, 0) > 0, f"Algorithm branch {b_key} was not exercised in Suite 1")
    return branch_stats


# ---------------------------------------------------------------------------
# 4. Suite 2: Theorem 2 (k <= 4 F_2 singleton closure, M_14, and R_m)
# ---------------------------------------------------------------------------

def build_rp3_crystallization() -> tuple[dict[int, list[int]], dict[int, int]]:
    c0 = {0: 5, 5: 0, 2: 7, 7: 2, 4: 1, 1: 4, 6: 3, 3: 6}
    c1 = {0: 7, 7: 0, 2: 5, 5: 2, 4: 3, 3: 4, 6: 1, 1: 6}
    c2 = {0: 1, 1: 0, 2: 3, 3: 2, 4: 5, 5: 4, 6: 7, 7: 6}
    c3 = {1: 2, 2: 1, 3: 0, 0: 3, 5: 6, 6: 5, 7: 4, 4: 7}
    return {i: [c0[i], c1[i], c2[i], c3[i]] for i in range(8)}, {i: i % 2 for i in range(8)}


def build_m14_module(offset: int = 0) -> tuple[dict[int, list[int]], dict[int, int], int, int]:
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
        mt, ms, la, rb = build_m14_module(idx * 100)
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
    tab = {remap[o]: [remap[x] for x in v] for o, v in tab_a.items()}
    sgn = {remap[o]: sgn_a[o] for o in tab_a}
    return tab, sgn, remap


def cancel_proper_2dipole_pair(
    table: dict[int, list[int]], signs: dict[int, int], u: int, v: int, expected_shared: tuple[int, int]
) -> tuple[dict[int, list[int]], dict[int, int]]:
    shared = tuple(c for c in range(4) if table[u][c] == v)
    check(shared == expected_shared, f"Expected shared colours {expected_shared} on ({u},{v}), got {shared}")
    other = tuple(c for c in range(4) if c not in shared)
    comp_map, _ = components(table, other)
    check(comp_map[u] != comp_map[v], f"2-dipole ({u},{v}) is improper (same {other}-component)")
    nt = {k: list(val) for k, val in table.items() if k not in (u, v)}
    ns = {k: val for k, val in signs.items() if k not in (u, v)}
    for c in other:
        nu, nv = table[u][c], table[v][c]
        nt[nu][c] = nv
        nt[nv][c] = nu
    verify_contracted_manifold_chart(nt, ns)
    return nt, ns


def canonical_coloured_table(table, colour_order=(0, 1, 2, 3)):
    """Minimise the ordered adjacency table over roots, with vertex names set by BFS."""
    rooted = []
    for root in table:
        number = {root: 0}
        queue = [root]
        adjacency = []
        for flag in queue:
            for colour in colour_order:
                other = table[flag][colour]
                if other not in number:
                    number[other] = len(queue)
                    queue.append(other)
                adjacency.append(number[other])
        rooted.append(tuple(adjacency))
    return min(rooted)


def check_s14_incidence_certificates(m, original_flag, table, sign, mirror, mirror_sign, mirror_flag):
    """Read the cyclic words, stopping blocks and seed certificates from the actual welds."""
    row_of, _ = components(table, (2, 3))
    col_of, _ = components(table, (0, 1))
    row_flags = [[original_flag[100*j + f] for f in (0, 4, 8, 10, 12)] for j in range(m)]
    col_flags = [[original_flag[100*j + f] for f in (0, 1, 2, 7)] for j in range(m)]
    outer_flags = [table[f[0]][2] for f in row_flags]
    rows = [[row_of[f] for f in group] for group in row_flags]
    cols = [[col_of[f] for f in group] for group in col_flags]
    inter = [col_of[f] for f in outer_flags]

    def word(t, s, flag, colours, name):
        return tuple(name[f] for f in ordered_cycle(t, flag, *colours, s))

    def same_necklace(word_a, word_b):
        return any(word_a == seq[i:] + seq[:i] for seq in (word_b, word_b[::-1]) for i in range(len(seq)))

    left_words = []
    right_words = []
    for j, ((a, b, c, d), (r0, r1, r2, r3, r4)) in enumerate(zip(cols, rows)):
        left = [(a, inter[j], c, b), (a, c, inter[j-1], d), (c, a), (b, a), (d, c)]
        right = [(r0, r2, r1, r3), (r3, r0), (r0, r1, r2, r4), (r4, r1), (r0, rows[(j+1) % m][1])]
        for f, want in zip(row_flags[j], left):
            check(same_necklace(word(table, sign, f, (2, 3), col_of), want), "14-flag left word")
        for f, want in zip(col_flags[j] + [outer_flags[j]], right):
            check(same_necklace(word(table, sign, f, (0, 1), row_of), want), "14-flag transposed word")
        left_words.extend(left)
        right_words.extend(right)

    all_columns = set(col_of.values())
    for group in cols:
        outside = all_columns.difference(group)
        check(closure(left_words, outside) == outside, "14-flag stopping block")
    check(closure(left_words, {group[0] for group in cols}) == all_columns, "14-flag forward seeds")
    check(closure(right_words, {group[0] for group in rows}) == set(row_of.values()), "14-flag transposed seeds")

    hm_col, _ = components(mirror, (0, 1))
    _, hm_rows = components(mirror, (2, 3))
    hm_words = [word(mirror, mirror_sign, min(group), (2, 3), hm_col) for group in hm_rows]
    hm_left = [[hm_col[mirror_flag[f]] for f in group] for group in col_flags]
    hm_right = [[hm_col[mirror_flag[len(table) + f]] for f in group] for group in row_flags]
    all_hm = set(hm_col.values())
    for group in hm_left:
        outside = all_hm.difference(group)
        check(closure(hm_words, outside) == outside, "14-flag mirror stopping block")
    seeds = {group[0] for group in hm_left} | {group[0] for group in hm_right[:-1]}
    check(len(seeds) == 2*m - 1 and closure(hm_words, seeds) == all_hm, "14-flag mirror upper certificate")

    def check_span(words, groups, vectors, width):
        labels = {idx: 0 for w in words for idx in w}
        for j, (r0, r1, r2, r3, r4) in enumerate(groups):
            labels.update({r0: vectors[j], r3: vectors[j], r1: vectors[j-1], r4: vectors[j-1],
                           r2: vectors[j] ^ vectors[j-1]})
        check(set(1 << i for i in range(width)).issubset(labels.values()), "14-flag missing basis vector")
        for w in words:
            check(len(set(w)) == len(w), "14-flag repeated literal in span certificate")
            for x in w:
                span = {0}
                for y in w:
                    if y != x:
                        span |= {v ^ labels[y] for v in span}
                check(labels[x] in span, "14-flag singleton would increase span")

    basis = [1 << j for j in range(m)]
    check_span(right_words, rows, basis, m)
    check_span(hm_words, hm_right, basis[:-1] + [0], m-1)


def verify_suite2_f2_k4_and_m14_rp3_chain() -> None:
    # (a1) Theorem 2(1) matrix core: all 8^4 = 4,096 matrices A in F_2^(3x4)
    allowed_vecs = [v for v in itertools.product((0, 1), repeat=3) if sum(v) in (0, 2, 3)]
    check(len(allowed_vecs) == 5, "Expected 5 vectors of weight in {0, 2, 3} in F_2^3")
    f2_3x4_checked = 0
    f2_3x4_bad = 0
    for cols_f2 in itertools.product(itertools.product((0, 1), repeat=3), repeat=4):
        f2_3x4_checked += 1
        if any(sum(c) == 1 for c in cols_f2):
            continue
        if any(sum(cols_f2[j][r] for j in range(4)) % 2 != 0 for r in range(3)):
            continue
        mat = [[cols_f2[j][r] for j in range(4)] for r in range(3)]
        if rank_f2(mat, 3, 4) == 3:
            f2_3x4_bad += 1
    check(f2_3x4_checked == 4096 and f2_3x4_bad == 0, "Theorem 2(1) F_2^(3x4) matrix check failed")

    # (a2) Universal singleton closure cl({v_0}) = V across all k in {1, 2, 3, 4} F_2-full-rank 2/4-flag systems:
    # Exhaustive for k in {1, 2, 3} and k = 4, N in {8, 10, 12}, plus 600 sampled across N in {14, 16}.
    exhaustive_profiles = [
        (1, (2,), (2,)),
        (1, (4,), (4,)),
        (2, (2, 2), (2, 2)),
        (2, (4, 2), (4, 2)),
        (2, (4, 4), (4, 4)),
        (3, (2, 2, 2), (2, 2, 2)),
        (3, (4, 2, 2), (4, 2, 2)),
        (3, (4, 4, 2), (4, 4, 2)),
        (3, (4, 4, 4), (4, 4, 4)),
        (4, (2, 2, 2, 2), (2, 2, 2, 2)),
        (4, (4, 2, 2, 2), (4, 2, 2, 2)),
        (4, (4, 4, 2, 2), (4, 4, 2, 2)),
        (5, (2, 2, 2, 2, 2), (2, 2, 2, 2, 2)),
        (5, (4, 2, 2, 2, 2), (4, 2, 2, 2, 2)),
    ]
    f2_small_checked = 0
    for k_val, col_lens, row_lens in exhaustive_profiles:
        b_ms = [r for r, rl in enumerate(row_lens) for _ in range(rl // 2)]
        b_perms = sorted(set(itertools.permutations(b_ms)))
        for bp in b_perms:
            for wp in b_perms:
                cols = []
                idx = 0
                for cl in col_lens:
                    if cl == 2:
                        cols.append((bp[idx], wp[idx]))
                        idx += 1
                    else:
                        cols.append((bp[idx], wp[idx], bp[idx + 1], wp[idx + 1]))
                        idx += 2
                if rank_f2(make_d_matrix(cols, k_val), k_val, k_val) != k_val - 1:
                    continue
                f2_small_checked += 1
                for v0 in range(k_val):
                    check(len(closure(cols, {v0})) == k_val, f"Theorem 2(1) violated on k={k_val} from root {v0}")
    rng = random.Random(271828)
    for col_lens, row_lens in (((4, 4, 4, 2), (4, 4, 4, 2)), ((4, 4, 4, 4), (4, 4, 4, 4))):
        b_ms = [r for r, rl in enumerate(row_lens) for _ in range(rl // 2)]
        got = 0
        for _ in range(1500):
            bp = list(b_ms)
            wp = list(b_ms)
            rng.shuffle(bp)
            rng.shuffle(wp)
            cols = []
            idx = 0
            for cl in col_lens:
                if cl == 2:
                    cols.append((bp[idx], wp[idx]))
                    idx += 1
                else:
                    cols.append((bp[idx], wp[idx], bp[idx + 1], wp[idx + 1]))
                    idx += 2
            if rank_f2(make_d_matrix(cols, 4), 4, 4) != 3:
                continue
            got += 1
            for v0 in range(4):
                check(len(closure(cols, {v0})) == 4, f"Theorem 2(1) violated at k=4, N={sum(col_lens)}")
            if got >= 300:
                break
        check(got == 300, "Insufficient k=4 F_2-full-rank samples")
    check(f2_small_checked > 500, "Expected > 500 exhaustive small-k F_2-full-rank systems")

    # (a3) Explicit sharp (k, N) = (5, 14) contracted S^3 stopping-block module M_14^S3, G_m^(14), and H_m^(14):
    c0_s14 = {0: 9, 9: 0, 1: 10, 10: 1, 2: 5, 5: 2, 3: 6, 6: 3, 4: 11, 11: 4, 7: 12, 12: 7, 8: 13, 13: 8}
    c1_s14 = {0: 11, 11: 0, 1: 10, 10: 1, 2: 13, 13: 2, 3: 6, 6: 3, 4: 9, 9: 4, 5: 8, 8: 5, 7: 12, 12: 7}
    c2_s14 = {0: 3, 3: 0, 1: 2, 2: 1, 4: 5, 5: 4, 6: 7, 7: 6, 8: 9, 9: 8, 10: 11, 11: 10, 12: 13, 13: 12}
    c3_s14 = {0: 1, 1: 0, 2: 3, 3: 2, 4: 7, 7: 4, 5: 6, 6: 5, 8: 9, 9: 8, 10: 11, 11: 10, 12: 13, 13: 12}
    m14_s3_tab = {i: [c0_s14[i], c1_s14[i], c2_s14[i], c3_s14[i]] for i in range(14)}
    m14_s3_sgn = {i: i % 2 for i in range(14)}
    verify_contracted_manifold_chart(m14_s3_tab, m14_s3_sgn)
    check(has_colour_pair_exchange(m14_s3_tab), "M_14^S3 must admit colour-pair exchange")
    # Explicit 6-step proper 2-dipole reduction of M_14^S3 to canonical 2-flag S^3 {12, 13}:
    cur_s14_t, cur_s14_s = m14_s3_tab, m14_s3_sgn
    for u_d, v_d, sh_c in (
        (1, 10, (0, 1)),
        (0, 11, (1, 3)),
        (2, 3, (2, 3)),
        (4, 9, (0, 1)),
        (5, 6, (0, 3)),
        (7, 8, (2, 3)),
    ):
        cur_s14_t, cur_s14_s = cancel_proper_2dipole_pair(cur_s14_t, cur_s14_s, u_d, v_d, sh_c)
    check(sorted(cur_s14_t) == [12, 13], "Expected M_14^S3 6-step reduction to reach {12, 13}")
    # Verify stopping block on M_14^S3, welded G_m^(14) (N=14m, k=5m), and symmetric H_m^(14) (N=28m-2, k=10m-1):
    for m_s14 in range(1, 9):
        ta_14: dict[int, list[int]] = {}
        sa_14: dict[int, int] = {}
        prev_rb_14 = None
        for idx_m in range(m_s14):
            off_m = 100 * idx_m
            for f_m, mt_m in m14_s3_tab.items():
                ta_14[f_m + off_m] = [x + off_m for x in mt_m]
                sa_14[f_m + off_m] = f_m % 2
            la_14, rb_14 = 6 + off_m, 3 + off_m
            if prev_rb_14 is not None:
                rm_m, lm_m = list(ta_14[prev_rb_14]), list(ta_14[la_14])
                s2_m, s3_m = (rm_m[2], lm_m[2], 2), (rm_m[3], lm_m[3], 3)
                for c_m in range(4):
                    ta_14[rm_m[c_m]][c_m] = lm_m[c_m]
                    ta_14[lm_m[c_m]][c_m] = rm_m[c_m]
                del ta_14[prev_rb_14], ta_14[la_14], sa_14[prev_rb_14], sa_14[la_14]
                insert_reverse_dipole(ta_14, sa_14, (0, 1), s2_m, s3_m)
            prev_rb_14 = rb_14
        rmp_14 = {o: i for i, o in enumerate(sorted(ta_14))}
        tg_14 = {rmp_14[o]: [rmp_14[x] for x in mt_m] for o, mt_m in ta_14.items()}
        sg_14 = {rmp_14[o]: sa_14[o] for o in ta_14}
        verify_contracted_manifold_chart(tg_14, sg_14)
        c23_14, p23_14 = components(tg_14, (2, 3))
        c01_14, p01_14 = components(tg_14, (0, 1))
        check(len(tg_14) == 14 * m_s14 and len(p23_14) == 5 * m_s14 and len(p01_14) == 5 * m_s14, "G_m^(14) size error")
        cols23_14 = [tuple(c23_14[f] for f in ordered_cycle(tg_14, min(p), 0, 1, sg_14)) for p in p01_14]
        cols01_14 = [tuple(c01_14[f] for f in ordered_cycle(tg_14, min(p), 2, 3, sg_14)) for p in p23_14]
        dm_14 = make_d_matrix(cols23_14, 5 * m_s14)
        check(
            rank_q(dm_14, 5 * m_s14, 5 * m_s14) == 5 * m_s14 - 1
            and rank_f2(dm_14, 5 * m_s14, 5 * m_s14) == 5 * m_s14 - 1
            and abs(reduced_cofactor_det(dm_14, 5 * m_s14)) == 1,
            "G_m^(14) homology check failed",
        )
        if m_s14 == 1:
            conn_14 = c01_14[rmp_14[6]]
            check(closure(cols01_14, {conn_14}) == {conn_14}, "M_14^S3 connector failed stopping-block isolation")
        if m_s14 <= 3:
            check(exact_min_seeds(cols01_14, 5 * m_s14) == m_s14, "G_m^(14) exact r_01 != m")
            check(exact_min_seeds(cols23_14, 5 * m_s14) == m_s14, "G_m^(14) exact r_23 != m")

        th_14, sh_14, _, mirror_flags = zero_dipole_mirror_weld(tg_14, sg_14, rmp_14[6])
        check_s14_incidence_certificates(m_s14, rmp_14, tg_14, sg_14, th_14, sh_14, mirror_flags)
        verify_contracted_manifold_chart(th_14, sh_14)
        check(len(th_14) == 28 * m_s14 - 2 and has_colour_pair_exchange(th_14), "H_m^(14) symmetry/size check failed")
        if m_s14 in (1, 2):
            c23_h14, p23_h14 = components(th_14, (2, 3))
            c01_h14, p01_h14 = components(th_14, (0, 1))
            cols23_h14 = [tuple(c23_h14[f] for f in ordered_cycle(th_14, min(p), 0, 1, sh_14)) for p in p01_h14]
            cols01_h14 = [tuple(c01_h14[f] for f in ordered_cycle(th_14, min(p), 2, 3, sh_14)) for p in p23_h14]
            check(exact_min_seeds(cols01_h14, 10 * m_s14 - 1) == 2 * m_s14 - 1, "H_m^(14) exact r_01 != 2m - 1")
            check(exact_min_seeds(cols23_h14, 10 * m_s14 - 1) == 2 * m_s14 - 1, "H_m^(14) exact r_23 != 2m - 1")
            check(reduce_sphere_by_proper_dipoles(th_14, sh_14) == 2, "H_m^(14) failed proper dipole reduction to S^3")

    # (b) Exhaustive k = 4, rank_Q(D) = 3 digon-connector stopping-block classification across N in {8, 10, 12, 14}
    for n_fl, col_lens, row_lens, exp_sys in (
        (8, (2, 2, 2, 2), (2, 2, 2, 2), 144),
        (10, (4, 2, 2, 2), (4, 2, 2, 2), 720),
        (12, (4, 4, 2, 2), (4, 4, 2, 2), 7200),
    ):
        b_ms = [r for r, rl in enumerate(row_lens) for _ in range(rl // 2)]
        b_perms = sorted(set(itertools.permutations(b_ms)))
        col_flags = []
        cur = 0
        for cl in col_lens:
            col_flags.append(tuple(range(cur, cur + cl)))
            cur += cl
        c01_of = [0] * n_fl
        for ic, cf in enumerate(col_flags):
            for f in cf:
                c01_of[f] = ic
        r4_count = sum(1 for rl in row_lens if rl == 4)
        c4_count = sum(1 for cl in col_lens if cl == 4)
        sys_cnt = 0
        hits_small = 0
        for bp in b_perms:
            for wp in b_perms:
                cols = []
                idx = 0
                for cl in col_lens:
                    if cl == 2:
                        cols.append((bp[idx], wp[idx]))
                        idx += 1
                    else:
                        cols.append((bp[idx], wp[idx], bp[idx + 1], wp[idx + 1]))
                        idx += 2
                if rank_q(make_d_matrix(cols, 4), 4, 4) != 3:
                    continue
                sys_cnt += 1
                fb = [[] for _ in range(4)]
                fw = [[] for _ in range(4)]
                for cf, cr in zip(col_flags, cols):
                    for f, r in zip(cf, cr):
                        (fb if f % 2 == 0 else fw)[r].append(f)
                # Row matchings depend only on r4_count bits:
                for rmask in range(1 << r4_count):
                    c2 = [0] * n_fl
                    c3 = [0] * n_fl
                    rbit = 0
                    for r, rl in enumerate(row_lens):
                        if rl == 2:
                            b0, w0 = fb[r][0], fw[r][0]
                            c2[b0] = c3[b0] = w0
                            c2[w0] = c3[w0] = b0
                        else:
                            b0, b1 = fb[r]
                            w0, w1 = fw[r]
                            if ((rmask >> rbit) & 1) == 0:
                                c2[b0] = w0; c2[w0] = b0; c2[b1] = w1; c2[w1] = b1
                                c3[w0] = b1; c3[b1] = w0; c3[w1] = b0; c3[b0] = w1
                            else:
                                c2[b0] = w1; c2[w1] = b0; c2[b1] = w0; c2[w0] = b1
                                c3[w1] = b1; c3[b1] = w1; c3[w0] = b0; c3[b0] = w0
                            rbit += 1
                    # Extract (2, 3)-cycles and check count == 4 and cl_01({3}) == {3}:
                    seen = [False] * n_fl
                    cols01: list[tuple[int, ...]] = []
                    for st in range(0, n_fl, 2):
                        if not seen[st]:
                            cyc_cids = []
                            x = st
                            while not seen[x]:
                                seen[x] = True
                                cyc_cids.append(c01_of[x])
                                y = c2[x]
                                seen[y] = True
                                cyc_cids.append(c01_of[y])
                                x = c3[y]
                            cols01.append(tuple(cyc_cids))
                    if len(cols01) != 4 or len(closure(cols01, {3})) == 4:
                        continue
                    sgn = {f: f % 2 for f in range(n_fl)}
                    for cmask in range(1 << c4_count):
                        tab = {f: [0, 0, c2[f], c3[f]] for f in range(n_fl)}
                        cbit = 0
                        for ic, cl in enumerate(col_lens):
                            cf = col_flags[ic]
                            if cl == 2:
                                tab[cf[0]][0] = tab[cf[0]][1] = cf[1]
                                tab[cf[1]][0] = tab[cf[1]][1] = cf[0]
                            else:
                                f0, f1, f2, f3 = cf
                                if ((cmask >> cbit) & 1) == 0:
                                    tab[f0][0] = f1; tab[f1][0] = f0; tab[f2][0] = f3; tab[f3][0] = f2
                                    tab[f1][1] = f2; tab[f2][1] = f1; tab[f3][1] = f0; tab[f0][1] = f3
                                else:
                                    tab[f0][1] = f1; tab[f1][1] = f0; tab[f2][1] = f3; tab[f3][1] = f2
                                    tab[f1][0] = f2; tab[f2][0] = f1; tab[f3][0] = f0; tab[f0][0] = f3
                                cbit += 1
                        if is_contracted_manifold_chart(tab, sgn):
                            hits_small += 1
        check(sys_cnt == exp_sys and hits_small == 0, f"Expected ({exp_sys}, 0) at N={n_fl}, got ({sys_cnt}, {hits_small})")

    # Exhaustive N = 14 (k = 4): 8,072 symmetry-reduced rank-3 systems x 64 = 516,608 completions -> 512 hits
    b_perms_14 = sorted(set(itertools.permutations([0, 0, 1, 1, 2, 2, 3])))
    check(len(b_perms_14) == 630, f"Expected 630 B/W slot distributions at N=14, got {len(b_perms_14)}")
    col_flags_14 = [(0, 1, 2, 3), (4, 5, 6, 7), (8, 9, 10, 11), (12, 13)]
    c01_of_14 = [f // 4 for f in range(14)]
    sgn_14 = {f: f % 2 for f in range(14)}
    valid_sys_14 = 0
    total_compl_14 = 0
    hits_14 = 0
    classes_14 = {}
    prototype, _, _, _ = build_m14_module()
    prototype_relabellings = {
        canonical_coloured_table(prototype, order) for order in itertools.permutations(range(4))
    }
    for bp in b_perms_14:
        if bp[6] not in (0, 3):
            continue
        b0 = (min(bp[0], bp[1]), max(bp[0], bp[1]))
        b1 = (min(bp[2], bp[3]), max(bp[2], bp[3]))
        b2 = (min(bp[4], bp[5]), max(bp[4], bp[5]))
        if not (b0 <= b1 <= b2):
            continue
        for wp in b_perms_14:
            if bp[6] == 0 and wp[6] == 2:
                continue
            cols = [
                (bp[0], wp[0], bp[1], wp[1]),
                (bp[2], wp[2], bp[3], wp[3]),
                (bp[4], wp[4], bp[5], wp[5]),
                (bp[6], wp[6]),
            ]
            dm = make_d_matrix(cols, 4)
            if rank_q(dm, 4, 4) != 3:
                continue
            valid_sys_14 += 1
            total_compl_14 += 64
            fb = [[] for _ in range(4)]
            fw = [[] for _ in range(4)]
            for cf, cr in zip(col_flags_14, cols):
                for f, r in zip(cf, cr):
                    (fb if f % 2 == 0 else fw)[r].append(f)
            det_abs = abs(reduced_cofactor_det(dm, 4))
            rf2_val = rank_f2(dm, 4, 4)
            for rmask in range(8):
                c2 = [0] * 14
                c3 = [0] * 14
                for r in (0, 1, 2):
                    b0_f, b1_f = fb[r]
                    w0_f, w1_f = fw[r]
                    if ((rmask >> r) & 1) == 0:
                        c2[b0_f] = w0_f; c2[w0_f] = b0_f; c2[b1_f] = w1_f; c2[w1_f] = b1_f
                        c3[w0_f] = b1_f; c3[b1_f] = w0_f; c3[w1_f] = b0_f; c3[b0_f] = w1_f
                    else:
                        c2[b0_f] = w1_f; c2[w1_f] = b0_f; c2[b1_f] = w0_f; c2[w0_f] = b1_f
                        c3[w1_f] = b1_f; c3[b1_f] = w1_f; c3[w0_f] = b0_f; c3[b0_f] = w0_f
                b0_3, w0_3 = fb[3][0], fw[3][0]
                c2[b0_3] = c3[b0_3] = w0_3
                c2[w0_3] = c3[w0_3] = b0_3
                seen = [False] * 14
                cols01 = []
                for st in range(0, 14, 2):
                    if not seen[st]:
                        cyc_cids = []
                        x = st
                        while not seen[x]:
                            seen[x] = True
                            cyc_cids.append(c01_of_14[x])
                            y = c2[x]
                            seen[y] = True
                            cyc_cids.append(c01_of_14[y])
                            x = c3[y]
                        cols01.append(tuple(cyc_cids))
                if len(cols01) != 4 or len(closure(cols01, {3})) == 4:
                    continue
                cl_conn_14 = closure(cols01, {3})
                for cmask in range(8):
                    tab = {f: [0, 0, c2[f], c3[f]] for f in range(14)}
                    for idx_c in (0, 1, 2):
                        f0, f1, f2, f3 = col_flags_14[idx_c]
                        if ((cmask >> idx_c) & 1) == 0:
                            tab[f0][0] = f1; tab[f1][0] = f0; tab[f2][0] = f3; tab[f3][0] = f2
                            tab[f1][1] = f2; tab[f2][1] = f1; tab[f3][1] = f0; tab[f0][1] = f3
                        else:
                            tab[f0][1] = f1; tab[f1][1] = f0; tab[f2][1] = f3; tab[f3][1] = f2
                            tab[f1][0] = f2; tab[f2][0] = f1; tab[f3][0] = f0; tab[f0][0] = f3
                    tab[12][0] = tab[12][1] = 13
                    tab[13][0] = tab[13][1] = 12
                    if is_contracted_manifold_chart(tab, sgn_14):
                        hits_14 += 1
                        key = canonical_coloured_table(tab)
                        classes_14[key] = classes_14.get(key, 0) + 1
                        check(cl_conn_14 == {3}, "N=14 stopping-block hit had |cl_01({3})| != 1")
                        check(det_abs == 2 and rf2_val == 2, f"Unexpected (|det|, rf2)=({det_abs}, {rf2_val}) at N=14")
                        check(has_colour_pair_exchange(tab), "N=14 stopping-block hit lacked colour-pair exchange")
    check(sorted(classes_14.values()) == [128] * 4, "N=14 colour-preserving class multiplicities")
    check(set(classes_14) <= prototype_relabellings, "N=14 hit outside the RP3 prototype colour orbit")
    check(
        valid_sys_14 == 8072 and total_compl_14 == 516608 and hits_14 == 512,
        f"Unexpected N=14 classification counts: ({valid_sys_14}, {total_compl_14}, {hits_14})",
    )

    # (c) Explicit M_14 verification, 3-step proper 2-dipole reduction to canonical 8-flag RP^3, and R_m chain
    m14_tab, m14_sgn, la0, rb0 = build_m14_module()
    check((la0, rb0) == (12, 13), "M_14 connector flags mismatch")
    verify_contracted_manifold_chart(m14_tab, m14_sgn)
    check(has_colour_pair_exchange(m14_tab), "M_14 must admit colour-pair exchange")
    tau_m14 = {
        0: 8, 8: 0, 1: 1, 2: 6, 6: 2, 3: 3, 4: 4, 5: 11, 11: 5, 7: 13, 13: 7, 9: 9, 10: 12, 12: 10
    }
    pi_col = (2, 3, 0, 1)
    for f in range(14):
        check(tau_m14[tau_m14[f]] == f, "tau_m14 must be an involution")
        for c in range(4):
            check(tau_m14[m14_tab[f][c]] == m14_tab[tau_m14[f]][pi_col[c]], "tau_m14 failed colour-pair relation")

    red12_t, red12_s = cancel_proper_2dipole_pair(m14_tab, m14_sgn, 7, 10, (2, 3))
    red10_t, red10_s = cancel_proper_2dipole_pair(red12_t, red12_s, 4, 11, (0, 3))
    red8_t, red8_s = cancel_proper_2dipole_pair(red10_t, red10_s, 2, 13, (2, 3))
    check(sorted(red8_t) == [0, 1, 3, 5, 6, 8, 9, 12], "Unexpected surviving flags after M_14 reduction")
    rp3_tab, _ = build_rp3_crystallization()
    iso_rp3 = {0: 0, 1: 7, 3: 5, 5: 3, 6: 6, 8: 4, 9: 1, 12: 2}
    for f, mates in red8_t.items():
        for c in range(4):
            check(iso_rp3[mates[c]] == rp3_tab[iso_rp3[f]][c], "Colour-preserving isomorphism to 8-flag RP^3 failed")

    # Welded #^m RP^3 chain R_m (m = 1..6)
    for m in range(1, 7):
        tab_r, sgn_r, rm_r = build_rp3_chain_rm(m)
        check(len(tab_r) == 14 * m, f"Expected 14m flags in R_{m}")
        verify_contracted_manifold_chart(tab_r, sgn_r)
        check(has_colour_pair_exchange(tab_r) == (m == 1), f"Unexpected colour-pair symmetry on R_{m}")
        c23_m, c23_p = components(tab_r, (2, 3))
        c01_m, c01_p = components(tab_r, (0, 1))
        k_r = 4 * m
        check(len(c23_p) == k_r and len(c01_p) == k_r, f"Expected 4m returns in R_{m}")
        check(all(len(p) in (2, 4) for p in c23_p) and all(len(p) in (2, 4) for p in c01_p), "R_m not 2/4-normalized")

        cols23 = [tuple(c23_m[f] for f in ordered_cycle(tab_r, min(p), 0, 1, sgn_r)) for p in c01_p]
        cols01 = [tuple(c01_m[f] for f in ordered_cycle(tab_r, min(p), 2, 3, sgn_r)) for p in c23_p]
        dm_r = make_d_matrix(cols23, k_r)
        check(rank_q(dm_r, k_r, k_r) == k_r - 1, f"R_{m} rank_Q != 4m - 1")
        check(abs(reduced_cofactor_det(dm_r, k_r)) == 2**m, f"R_{m} |det| != 2^m")
        check(rank_f2(dm_r, k_r, k_r) == 3 * m - 1, f"R_{m} rank_F2 != 3m - 1")

        # Verify Z_m-cyclic 4-column formula, stopping blocks B_j^RP3, and explicit closures:
        r_map = {}
        c_map = {}
        for j in range(m):
            off = 100 * j
            r_map[(j, 0)] = c23_m[rm_r[0 + off]]
            r_map[(j, 1)] = c23_m[rm_r[2 + off]]
            r_map[(j, 2)] = c23_m[rm_r[1 + off]]
            r_map[(j, 3)] = c23_m[rm_r[7 + off]]
            c_map[(j, 0)] = c01_m[rm_r[0 + off]]
            c_map[(j, 1)] = c01_m[rm_r[4 + off]]
            c_map[(j, 2)] = c01_m[rm_r[8 + off]]
        check(len(set(r_map.values())) == k_r, "Row label collision in R_m")
        actual_multiset = sorted(
            min(
                tuple(col[sh:] + col[:sh])
                for sh in range(0, len(col), 2)
            )
            for col in cols23
        )
        expected_cols = []
        for j in range(m):
            expected_cols.extend(
                [
                    (r_map[(j, 0)], r_map[(j, 2)], r_map[(j, 1)], r_map[(j, 2)]),
                    (r_map[(j, 1)], r_map[(j, 3)], r_map[(j, 2)], r_map[(j, 0)]),
                    (r_map[(j, 2)], r_map[(j, 0)], r_map[(j, 3)], r_map[(j, 1)]),
                    (r_map[((j + 1) % m, 0)], r_map[(j, 1)]),
                ]
            )
        expected_multiset = sorted(
            min(tuple(col[sh:] + col[:sh]) for sh in range(0, len(col), 2)) for col in expected_cols
        )
        check(actual_multiset == expected_multiset, f"R_{m} Z_m-cyclic 4-column formula mismatch")

        for j in range(m):
            bj = {c_map[(j, 0)], c_map[(j, 1)], c_map[(j, 2)]}
            comp = set(range(k_r)) - bj
            check(closure(cols01, comp) == comp, f"B_{j}^RP3 failed stopping-block test on R_{m}")
        s01_r = {c_map[(j, 1)] for j in range(m)}
        check(len(s01_r) == m and len(closure(cols01, s01_r)) == k_r, f"Explicit m-seed 01-closure failed on R_{m}")
        s23_r = {r_map[(0, 0)]}
        check(len(closure(cols23, s23_r)) == k_r, f"Explicit 1-seed 23-closure failed on R_{m}")
        if m <= 4:
            check(exact_min_seeds(cols01, k_r) == m, f"exact_min_seeds(cols01) != m on R_{m}")
            check(exact_min_seeds(cols23, k_r) == 1, f"exact_min_seeds(cols23) != 1 on R_{m}")


# ---------------------------------------------------------------------------
# 5. Suite 3: Lemma 2, Theorem 3 (H_m & R_m^sym), and Corollary 1 round-trip
# ---------------------------------------------------------------------------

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
    tab = {remap[o]: [remap[x] for x in v] for o, v in tab_a.items()}
    sgn = {remap[o]: sgn_a[o] for o in tab_a}
    return tab, sgn, remap


def zero_dipole_mirror_weld(
    tab_x: dict[int, list[int]], sgn_x: dict[int, int], u0: int
) -> tuple[dict[int, list[int]], dict[int, int], dict[int, int], dict[int, int]]:
    nx = len(tab_x)
    pi_col = (2, 3, 0, 1)
    check(sgn_x[u0] == 0, "Lemma 2 requires black weld flag u0")
    _, p01 = components(tab_x, (0, 1))
    _, p23 = components(tab_x, (2, 3))
    c01_u0 = next(p for p in p01 if u0 in p)
    c23_u0 = next(p for p in p23 if u0 in p)
    check(len(c01_u0) == 2 and len(c23_u0) == 4, "Lemma 2 requires u0 on (0,1)-digon and (2,3)-4-gon")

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
    tab_sym = {remap[o]: [remap[x] for x in v] for o, v in tab.items()}
    sgn_sym = {remap[o]: sgn[o] for o in tab}
    phi = {}
    for f in tab_x:
        if f != u0:
            phi[remap[f]] = remap[f + nx]
            phi[remap[f + nx]] = remap[f]
    return tab_sym, sgn_sym, phi, remap


def reduce_sphere_by_proper_dipoles(table: dict[int, list[int]], signs: dict[int, int]) -> int:
    """Greedily cancel proper 3-dipoles (1-dipoles) and proper 2-dipoles while preserving contractedness
    (or reducing to the canonical 2-flag S^3 crystallization)."""
    cur_t = {k: list(v) for k, v in table.items()}
    cur_s = dict(signs)
    while len(cur_t) > 2:
        did = False
        nodes = sorted(cur_t)
        # First try proper 3-dipole (flags sharing 3 colours whose remaining colour connects distinct components,
        # or if len == 4 / contractedness preserved) or proper 2-dipole preserving contractedness:
        for idx_u, u in enumerate(nodes):
            for v in nodes[idx_u + 1 :]:
                shared = [c for c in range(4) if cur_t[u][c] == v]
                if len(shared) not in (2, 3):
                    continue
                other = [c for c in range(4) if c not in shared]
                if len(shared) == 2:
                    cm, _ = components(cur_t, tuple(other))
                    if cm[u] == cm[v]:
                        continue
                else:
                    c_rem = other[0]
                    keep3 = tuple(shared)
                    cm3, _ = components(cur_t, keep3)
                    # Cancel 3-dipole only if it does not disconnect or create self-loop, and preserves contractedness
                    if cur_t[u][c_rem] == v:
                        continue
                nt = {k: list(val) for k, val in cur_t.items() if k not in (u, v)}
                ns = {k: val for k, val in cur_s.items() if k not in (u, v)}
                ok_rewire = True
                for c in other:
                    nu, nv = cur_t[u][c], cur_t[v][c]
                    if nu == nv:
                        ok_rewire = False
                        break
                    nt[nu][c] = nv
                    nt[nv][c] = nu
                if ok_rewire and is_contracted_manifold_chart(nt, ns):
                    cur_t, cur_s = nt, ns
                    did = True
                    break
            if did:
                break
        if not did:
            break
    verify_contracted_manifold_chart(cur_t, cur_s)
    return len(cur_t)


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


def encode_and_decode_unnamed_roundtrip(
    table: dict[int, list[int]],
    signs: dict[int, int],
    rng_seed: int = 0,
    branch_stats: dict[str, int] | None = None,
) -> tuple[int, int, int]:
    verify_contracted_manifold_chart(table, signs)
    rng = random.Random(rng_seed)
    c23_map, c23_parts = components(table, (2, 3))
    c01_map, c01_parts = components(table, (0, 1))
    k = len(c23_parts)
    check(len(c01_parts) == k, "Row and column counts must match")
    check(all(len(p) in (2, 4) for p in c01_parts) and all(len(p) in (2, 4) for p in c23_parts), "Not 2/4-normalized")

    row_cycles_m0 = [ordered_cycle(table, min(p), 2, 3, signs) for p in c23_parts]
    flag_to_m0 = {f: (r_id, s_idx) for r_id, cyc in enumerate(row_cycles_m0) for s_idx, f in enumerate(cyc)}
    col_flag_cycles = [ordered_cycle(table, min(p), 0, 1, signs) for p in c01_parts]
    cols_abstract = [tuple(c23_map[f] for f in cyc) for cyc in col_flag_cycles]

    seeds = enhanced_cascade_bypass_bootstrap_phi4(cols_abstract, k, root=0, branch_stats=branch_stats)
    if k >= 2:
        check(len(seeds) <= (3 * k + 1) // 5, "Corollary 1 seed count exceeded floor((3k+1)/5)")

    def try_simulate_circle(c_idx: int, known_set: set[int], committed_cancels: list[tuple[int, int, set[int]]]):
        cyc = col_flag_cycles[c_idx]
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

    k_cur = set(seeds)
    cancels_cur: dict[int, list[tuple[int, int, set[int]]]] = {c: [] for c in range(k)}
    all_witnesses = []
    changed = True
    while changed:
        changed = False
        for c_idx in range(k):
            res = try_simulate_circle(c_idx, k_cur, cancels_cur[c_idx])
            if res is not None:
                t_row, wf, wl, new_c = res
                cancels_cur[c_idx].extend(new_c)
                all_witnesses.append((c_idx, wf, wl, t_row))
                k_cur.add(t_row)
                changed = True
                break
    check(len(k_cur) == k, "Witness schedule failed to register all rows")

    open_paren_flags: set[int] = set()
    close_paren_flags: set[int] = set()
    for _, wf, wl, _ in all_witnesses:
        check(wf not in open_paren_flags and wl not in close_paren_flags, "Duplicate parenthesis flag")
        open_paren_flags.add(wf)
        close_paren_flags.add(wl)

    jump_m0_flag: dict[int, int] = {}
    jump_m1_flag: dict[int, int] = {}
    used_jump_endpoints: set[int] = set()
    for c_idx in range(k):
        for pf, qf, _ in cancels_cur[c_idx]:
            check(pf not in used_jump_endpoints and qf not in used_jump_endpoints, "Overlapping jump endpoint")
            check(pf not in open_paren_flags and pf not in close_paren_flags, "Jump/paren collision on pf")
            check(qf not in open_paren_flags and qf not in close_paren_flags, "Jump/paren collision on qf")
            check(c23_map[pf] == c23_map[qf], "Jump must stay within one row")
            used_jump_endpoints.update((pf, qf))
            if signs[pf] == 0 and signs[qf] == 1:
                jump_m1_flag[pf] = qf
                jump_m1_flag[qf] = pf
            else:
                check(signs[pf] == 1 and signs[qf] == 0, "Jump endpoints must have opposite shores")
                jump_m0_flag[pf] = qf
                jump_m0_flag[qf] = pf

    pi = list(range(k))
    rng.shuffle(pi)
    row_cycles_m1: list[list[int]] = [[] for _ in range(k)]
    secret_align: dict[int, tuple[int, int]] = {}
    flag_to_m1: dict[int, tuple[int, int]] = {}
    for r0 in range(k):
        r1 = pi[r0]
        cyc0 = row_cycles_m0[r0]
        rlen = len(cyc0)
        off = rng.choice(list(range(0, rlen, 2)))
        d = rng.choice((1, -1))
        secret_align[r0] = (off, d)
        cyc1 = [0] * rlen
        for s0, f in enumerate(cyc0):
            s1 = (off + d * s0) % rlen
            cyc1[s1] = f
            flag_to_m1[f] = (r1, s1)
        row_cycles_m1[r1] = cyc1

    l0 = [len(c) for c in row_cycles_m0]
    c0_m0, c2_m0, c3_m0, sign_m0 = {}, {}, {}, {}
    open_m0, close_m0, jumps_m0 = set(), set(), {}
    for f, slot0 in flag_to_m0.items():
        sign_m0[slot0] = signs[f]
        c0_m0[slot0] = flag_to_m0[table[f][0]]
        c2_m0[slot0] = flag_to_m0[table[f][2]]
        c3_m0[slot0] = flag_to_m0[table[f][3]]
        if f in open_paren_flags:
            open_m0.add(slot0)
        if f in close_paren_flags:
            close_m0.add(slot0)
        if f in jump_m0_flag:
            jumps_m0[slot0] = flag_to_m0[jump_m0_flag[f]]

    l1 = [len(c) for c in row_cycles_m1]
    c1_m1, jumps_m1 = {}, {}
    for f, slot1 in flag_to_m1.items():
        c1_m1[slot1] = flag_to_m1[table[f][1]]
        if f in jump_m1_flag:
            jumps_m1[slot1] = flag_to_m1[jump_m1_flag[f]]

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

    def step_forward(slot0: tuple[int, int]) -> tuple[str, tuple[int, int]] | None:
        if sign_m0[slot0] == 0:
            cur = c0_m0[slot0]
            while cur in jumps_m0:
                cur = c0_m0[jumps_m0[cur]]
            return "M0", cur
        slot1 = to_m1(slot0)
        if slot1 is None:
            return None
        cur1 = c1_m1[slot1]
        while cur1 in jumps_m1:
            cur1 = c1_m1[jumps_m1[cur1]]
        return "M1", cur1

    def step_backward(slot0: tuple[int, int]) -> tuple[str, tuple[int, int]] | None:
        if sign_m0[slot0] == 0:
            slot1 = to_m1(slot0)
            if slot1 is None:
                return None
            cur1 = c1_m1[slot1]
            while cur1 in jumps_m1:
                cur1 = c1_m1[jumps_m1[cur1]]
            return "M1", cur1
        cur0 = c0_m0[slot0]
        while cur0 in jumps_m0:
            cur0 = c0_m0[jumps_m0[cur0]]
        return "M0", cur0

    open_list = list(open_m0)
    rng.shuffle(open_list)
    while len(reg_pi) < k:
        progressed = False
        for start0 in open_list:
            if start0[0] not in reg_pi:
                continue
            cur0, depth, ok_walk, steps = start0, 0, True, 0
            end0 = start0
            while True:
                steps += 1
                if steps > len(table) + 2 or cur0[0] not in reg_pi:
                    ok_walk = False
                    break
                if cur0 in open_m0:
                    depth += 1
                if cur0 in close_m0:
                    depth -= 1
                    if depth == 0:
                        end0 = cur0
                        break
                res = step_forward(cur0)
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
            in_exit = step_backward(start0)
            out_exit = step_forward(end0)
            check(in_exit is not None and out_exit is not None and {in_exit[0], out_exit[0]} == {"M0", "M1"}, "Bad exits")
            s_m0 = in_exit[1] if in_exit[0] == "M0" else out_exit[1]
            s_m1 = in_exit[1] if in_exit[0] == "M1" else out_exit[1]
            if s_m0[0] not in reg_pi:
                reg_pi[s_m0[0]] = s_m1[0]
                inv_reg_pi[s_m1[0]] = s_m0[0]
                progressed = True
        check(progressed, "Unnamed order-free decoder stalled")

    check([reg_pi[r0] for r0 in range(k)] == pi, "Decoded row permutation pi mismatch")
    for f, mates in table.items():
        s0 = flag_to_m0[f]
        m1_in_1 = c1_m1[to_m1(s0)]  # type: ignore[arg-type]
        recon = [c0_m0[s0], to_m0_known(m1_in_1, inv_reg_pi[m1_in_1[0]]), c2_m0[s0], c3_m0[s0]]
        check(recon == [flag_to_m0[m] for m in mates], "Reconstructed 4-coloured chart mismatch")
    return len(seeds), k, len(used_jump_endpoints) // 2


def verify_suite3_mirror_weld_symmetric_chains_and_decoder(branch_stats: dict[str, int]) -> None:
    pi_col = (2, 3, 0, 1)

    # (a) Theorem 3(1): Colour-pair-symmetric contracted S^3 chain H_m (m = 1..6)
    for m in range(1, 7):
        tab_g, sgn_g, rm_g = build_two_orientation_s3_chain_gm(m)
        check(has_colour_pair_exchange(tab_g) == (m == 1), f"Expected G_{m} colour-pair exchange == (m==1)")
        ng = len(tab_g)
        u0_g = rm_g[8]  # surviving black flag a^(0) on outer (0, 1)-digon
        tab_h, sgn_h, phi_h, rmap_h = zero_dipole_mirror_weld(tab_g, sgn_g, u0_g)
        check(len(tab_h) == 32 * m - 2, f"Expected N = 32m - 2 in H_{m}")
        verify_contracted_manifold_chart(tab_h, sgn_h)
        check(has_colour_pair_exchange(tab_h), f"H_{m} failed has_colour_pair_exchange")

        # Verify explicit involutive graph automorphism Phi:
        check(len(phi_h) == len(tab_h), "Phi domain mismatch")
        for x, px in phi_h.items():
            check(phi_h[px] == x and px != x and sgn_h[px] == 1 - sgn_h[x], "Phi involution/shore check failed")
            for c in range(4):
                check(phi_h[tab_h[x][c]] == tab_h[px][pi_col[c]], "Phi failed colour-pair exchange on H_m")

        c23_h, p23_h = components(tab_h, (2, 3))
        c01_h, p01_h = components(tab_h, (0, 1))
        k_h = 10 * m - 1
        check(len(p23_h) == k_h and len(p01_h) == k_h, f"Expected k = 10m - 1 in H_{m}")
        check(all(len(p) in (2, 4) for p in p23_h) and all(len(p) in (2, 4) for p in p01_h), f"H_{m} not 2/4-normalized")

        cols23_h = [tuple(c23_h[f] for f in ordered_cycle(tab_h, min(p), 0, 1, sgn_h)) for p in p01_h]
        cols01_h = [tuple(c01_h[f] for f in ordered_cycle(tab_h, min(p), 2, 3, sgn_h)) for p in p23_h]
        dm_h = make_d_matrix(cols23_h, k_h)
        check(rank_q(dm_h, k_h, k_h) == k_h - 1 and rank_f2(dm_h, k_h, k_h) == k_h - 1, f"H_{m} rank mismatch")
        check(abs(reduced_cofactor_det(dm_h, k_h)) == 1, f"H_{m} |det| != 1")

        # Identify B_j in G_m and ~W_{j,b} in ~G_m by tracking module flags in M_16:
        # In M_16 (before welding):
        #   (0,1)-columns: {0,7,14,15}, {1,6,13,12}? Let's recover from G_m directly!
        cg23_m, cg23_p = components(tab_g, (2, 3))
        cg01_m, cg01_p = components(tab_g, (0, 1))
        # For each module j in 0..m-1, the 4 interior (0,1)-columns B_j of module j are those whose 4 flags
        # all come from {rm_g[f + 100*j] for f in 0..15 if f not in (8, 9)}:
        b_blocks = []
        c_j0_seeds = set()
        for j in range(m):
            mod_int_flags = {rm_g[f + 100 * j] for f in range(16) if f not in (8, 9)}
            bj = {c01_h[rmap_h[f]] for f in mod_int_flags}
            check(len(bj) == 4, f"Expected 4 columns in B_{j} of H_{m}")
            comp_bj = set(range(k_h)) - bj
            check(closure(cols01_h, comp_bj) == comp_bj, f"B_{j} failed stopping-block test in H_{m}")
            b_blocks.append(bj)
            c_j0_seeds.add(c01_h[rmap_h[rm_g[0 + 100 * j]]])
        check(len(set().union(*b_blocks)) == 4 * m, "B_j blocks must be pairwise disjoint in H_m")

        # Mirror columns ~c_{j, s} (via rows r_{j, s} of G_m):
        # In M_16:
        #   r_{j, 0}: 4-gon containing flag 0 + 100*j (and a=8 at j=0)
        #   r_{j, 1}: 4-gon containing flag 4 + 100*j (and b=9 at j=m-1)
        #   r_{j, 2}: third 4-gon of module j
        #   r_{j, 3}, r_{j, 4}: the two 2-gons of module j
        mirror_col: dict[tuple[int, int], int] = {}
        for j in range(m):
            f_r0 = rm_g[0 + 100 * j]
            f_r1 = rm_g[4 + 100 * j]
            if j > 0:
                mirror_col[(j, 0)] = c01_h[rmap_h[f_r0 + ng]]
            mirror_col[(j, 1)] = c01_h[rmap_h[f_r1 + ng]]
            mod_all_g = {rm_g[f + 100 * j] for f in range(16) if (f + 100 * j) in rm_g}
            r0_id, r1_id = cg23_m[f_r0], cg23_m[f_r1]
            other_rids = sorted({cg23_m[f] for f in mod_all_g} - {r0_id, r1_id})
            r4_gons = [rid for rid in other_rids if len(cg23_p[rid]) == 4]
            r2_gons = [rid for rid in other_rids if len(cg23_p[rid]) == 2]
            check(len(r4_gons) == 1 and len(r2_gons) == 2, "Unexpected row lengths in M_16 module")
            f_r2 = min(cg23_p[r4_gons[0]])
            f_r3 = min(cg23_p[r2_gons[0]])
            f_r4 = min(cg23_p[r2_gons[1]])
            mirror_col[(j, 2)] = c01_h[rmap_h[f_r2 + ng]]
            mirror_col[(j, 3)] = c01_h[rmap_h[f_r3 + ng]]
            mirror_col[(j, 4)] = c01_h[rmap_h[f_r4 + ng]]

        for j in range(m - 1):
            yj = {mirror_col[(j, 1)], mirror_col[(j + 1, 0)], mirror_col[(j + 1, 2)]}
            dj = {mirror_col[(j, 3)], mirror_col[(j, 4)]}
            for b_idx in (3, 4):
                w_jb = yj | dj | {mirror_col[(j + 1, b_idx)]}
                check(len(w_jb) == 6 and len(w_jb & set().union(*b_blocks)) == 0, "~W_{j,b} overlap error")
                comp_w = set(range(k_h)) - w_jb
                check(closure(cols01_h, comp_w) == comp_w, f"~W_{{{j},{b_idx}}} failed stopping-block test in H_{m}")

        s01_h = c_j0_seeds | {mirror_col[(j, 1)] for j in range(m - 1)}
        check(len(s01_h) == 2 * m - 1 and len(closure(cols01_h, s01_h)) == k_h, f"Explicit (2m-1)-seed 01-closure failed on H_{m}")
        # Apply Phi directly to s01_h to obtain the symmetric (2m-1)-seed (2,3)-closing set!
        s23_h = {c23_h[phi_h[min(p01_h[cid])]] for cid in s01_h}
        check(len(s23_h) == 2 * m - 1 and len(closure(cols23_h, s23_h)) == k_h, f"Phi-mapped (2m-1)-seed 23-closure failed on H_{m}")

        if m in (1, 2):
            check(exact_min_seeds(cols01_h, k_h) == 2 * m - 1, f"exact_min_seeds(01) != 2m-1 on H_{m}")
            check(exact_min_seeds(cols23_h, k_h) == 2 * m - 1, f"exact_min_seeds(23) != 2m-1 on H_{m}")
            rem_flags = reduce_sphere_by_proper_dipoles(tab_h, sgn_h)
            check(rem_flags == 2, f"Expected H_{m} to reduce by proper dipoles to 2-flag S^3, stopped at {rem_flags}")
            if regina is not None:
                tri = regina.Triangulation3.fromGluings(
                    len(tab_h),
                    [(f, c, tab_h[f][c], regina.Perm4()) for f in range(len(tab_h)) for c in range(4) if sgn_h[f] == 0],
                )
                check(tri.isSphere(), f"Regina sphere recognition failed on H_{m}")

    # (b) Theorem 3(2): Colour-pair-symmetric contracted QHS^3 chain R_m^sym (m = 1..6)
    for m in range(1, 7):
        tab_r, sgn_r, rm_r = build_rp3_chain_rm(m)
        u0_r = rm_r[12]
        tab_rs, sgn_rs, phi_rs, rmap_rs = zero_dipole_mirror_weld(tab_r, sgn_r, u0_r)
        check(len(tab_rs) == 28 * m - 2, f"Expected N = 28m - 2 in R_{m}^sym")
        verify_contracted_manifold_chart(tab_rs, sgn_rs)
        check(has_colour_pair_exchange(tab_rs), f"R_{m}^sym failed has_colour_pair_exchange")
        for x, px in phi_rs.items():
            check(phi_rs[px] == x and px != x and sgn_rs[px] == 1 - sgn_rs[x], "Phi_rs involution failed")
            for c in range(4):
                check(phi_rs[tab_rs[x][c]] == tab_rs[px][pi_col[c]], "Phi_rs colour-pair exchange failed")

        c23_rs, p23_rs = components(tab_rs, (2, 3))
        c01_rs, p01_rs = components(tab_rs, (0, 1))
        k_rs = 8 * m - 1
        check(len(p23_rs) == k_rs and len(p01_rs) == k_rs, f"Expected k = 8m - 1 in R_{m}^sym")
        check(all(len(p) in (2, 4) for p in p23_rs) and all(len(p) in (2, 4) for p in p01_rs), f"R_{m}^sym not 2/4-normalized")

        cols23_rs = [tuple(c23_rs[f] for f in ordered_cycle(tab_rs, min(p), 0, 1, sgn_rs)) for p in p01_rs]
        cols01_rs = [tuple(c01_rs[f] for f in ordered_cycle(tab_rs, min(p), 2, 3, sgn_rs)) for p in p23_rs]
        dm_rs = make_d_matrix(cols23_rs, k_rs)
        check(rank_q(dm_rs, k_rs, k_rs) == k_rs - 1, f"R_{m}^sym rank_Q mismatch")
        check(abs(reduced_cofactor_det(dm_rs, k_rs)) == 2 ** (2 * m), f"R_{m}^sym |det| != 2^(2m)")

        for j in range(m):
            off = 100 * j
            bj_rs = {c01_rs[rmap_rs[rm_r[f + off]]] for f in (0, 4, 8)}
            comp_bj = set(range(k_rs)) - bj_rs
            check(len(bj_rs) == 3 and closure(cols01_rs, comp_bj) == comp_bj, f"B_{j}^RP3 failed in R_{m}^sym")
        s01_rs = {c01_rs[rmap_rs[rm_r[4 + 100 * j]]] for j in range(m)}
        check(len(s01_rs) == m and len(closure(cols01_rs, s01_rs)) == k_rs, f"Explicit m-seed 01-closure failed on R_{m}^sym")
        s23_rs = {c23_rs[phi_rs[min(p01_rs[cid])]] for cid in s01_rs}
        check(len(s23_rs) == m and len(closure(cols23_rs, s23_rs)) == k_rs, f"Phi-mapped m-seed 23-closure failed on R_{m}^sym")
        if m in (1, 2):
            check(exact_min_seeds(cols01_rs, k_rs) == m, f"exact_min_seeds(01) != m on R_{m}^sym")
            check(exact_min_seeds(cols23_rs, k_rs) == m, f"exact_min_seeds(23) != m on R_{m}^sym")

    # (c) Corollary 1 unnamed transposed-chart (M_0, M_1) round-trip decoding at r <= floor((3*k + 1)/5)
    for idx in range(25):
        steps = 4 + (idx % 12)
        tab_s, sgn_s = build_random_dipole_sphere(steps, seed=8100 + idx)
        encode_and_decode_unnamed_roundtrip(tab_s, sgn_s, rng_seed=9100 + idx, branch_stats=branch_stats)

    for m in range(1, 6):
        tab_r, sgn_r, _ = build_rp3_chain_rm(m)
        encode_and_decode_unnamed_roundtrip(tab_r, sgn_r, rng_seed=9200 + m, branch_stats=branch_stats)
        tab_r_tr = {f: [v[2], v[3], v[0], v[1]] for f, v in tab_r.items()}
        encode_and_decode_unnamed_roundtrip(tab_r_tr, sgn_r, rng_seed=9250 + m, branch_stats=branch_stats)

    for m in range(1, 5):
        tab_r, sgn_r, rm_r = build_rp3_chain_rm(m)
        tab_rs, sgn_rs, _, _ = zero_dipole_mirror_weld(tab_r, sgn_r, rm_r[12])
        encode_and_decode_unnamed_roundtrip(tab_rs, sgn_rs, rng_seed=9300 + m, branch_stats=branch_stats)

        tab_g, sgn_g, rm_g = build_two_orientation_s3_chain_gm(m)
        tab_h, sgn_h, _, _ = zero_dipole_mirror_weld(tab_g, sgn_g, rm_g[8])
        encode_and_decode_unnamed_roundtrip(tab_h, sgn_h, rng_seed=9400 + m, branch_stats=branch_stats)
        tab_h_tr = {f: [v[2], v[3], v[0], v[1]] for f, v in tab_h.items()}
        encode_and_decode_unnamed_roundtrip(tab_h_tr, sgn_h, rng_seed=9450 + m, branch_stats=branch_stats)


def main() -> None:
    t_start = time.time()
    print("Running Suite 1: Phi_4 barrier-epoch potential, Lemma 1 exhaustive finite cases, & Theorem 1 (3/5)...")
    b_stats = verify_suite1_phi4_and_three_fifths_bound()
    print(f"  Suite 1 passed ({CHECKS_PASSED} checks so far; branch stats = {b_stats}).")

    print("Running Suite 2: Theorem 2 (k <= 4 F_2 singleton closure, exhaustive N in {8..14}, M_14, & R_m)...")
    verify_suite2_f2_k4_and_m14_rp3_chain()
    print(f"  Suite 2 passed ({CHECKS_PASSED} checks so far).")

    print("Running Suite 3: Lemma 2, Theorem 3 symmetric chains (H_m & R_m^sym), & Corollary 1 round-trip...")
    verify_suite3_mirror_weld_symmetric_chains_and_decoder(b_stats)
    elapsed = time.time() - t_start
    print(f"ALL {CHECKS_PASSED} EXACT CHECKS PASSED in {elapsed:.2f}s.")


if __name__ == "__main__":
    main()
