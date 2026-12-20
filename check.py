#!/usr/bin/env python3
"""Strict independent checker for A(52, 14, 8) = D(52, 8, 2) packings.

Checks:
- Ground set labels are distinct integers in 0..51 (52 points).
- Every block has exact size 8 with distinct elements in 0..51.
- All blocks are distinct.
- Every pair of points (out of C(52,2) = 1326) occurs in at most one block.
- Every pair of distinct blocks intersects in at most one point (Hamming distance >= 14).
Also includes damaged and relabeled self-tests when run with --self-test.
"""
import json
import random
import sys
from collections import Counter


def verify_packing(blocks, n=52, w=8, expected_b=None):
    errors = []
    if not isinstance(blocks, list):
        return False, ["blocks must be a list"], {}
    b = len(blocks)
    if expected_b is not None and b != expected_b:
        errors.append(f"expected {expected_b} blocks, got {b}")

    seen_blocks = set()
    point_deg = Counter()
    pair_counts = Counter()
    block_sets = []

    for idx, blk in enumerate(blocks):
        if not isinstance(blk, list):
            errors.append(f"block {idx} is not a list")
            continue
        if len(blk) != w:
            errors.append(f"block {idx} has size {len(blk)}, expected {w}")
        if not all(isinstance(x, int) and not isinstance(x, bool) for x in blk):
            errors.append(f"block {idx} has non-integer elements")
            continue
        if len(set(blk)) != len(blk):
            errors.append(f"block {idx} has duplicate elements")
        bad = [x for x in blk if x < 0 or x >= n]
        if bad:
            errors.append(f"block {idx} has out-of-range labels {bad}")
        s = frozenset(blk)
        if s in seen_blocks:
            errors.append(f"block {idx} is a duplicate block")
        seen_blocks.add(s)
        block_sets.append(s)
        for x in s:
            point_deg[x] += 1
        pts = sorted(s)
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                pair_counts[(pts[i], pts[j])] += 1

    # Check all C(n,2) = 1326 pairs
    repeated_pairs = [p for p, c in pair_counts.items() if c > 1]
    if repeated_pairs:
        errors.append(f"{len(repeated_pairs)} repeated pairs, e.g. {repeated_pairs[:5]}")

    # Independently check all pairwise block intersections and Hamming distances
    inter_hist = Counter()
    bad_intersections = []
    for i in range(len(block_sets)):
        for j in range(i + 1, len(block_sets)):
            k = len(block_sets[i] & block_sets[j])
            inter_hist[k] += 1
            hamming = len(block_sets[i] ^ block_sets[j])
            if k > 1 or hamming < 2 * w - 2:
                bad_intersections.append((i, j, k, hamming))
    if bad_intersections:
        errors.append(f"{len(bad_intersections)} bad block intersections, e.g. {bad_intersections[:5]}")

    total_pairs = n * (n - 1) // 2
    used_pairs = sum(1 for c in pair_counts.values() if c == 1)
    deg_hist = Counter(point_deg.get(p, 0) for p in range(n))
    stats = {
        "n": n,
        "w": w,
        "b": b,
        "total_point_pairs": total_pairs,
        "used_pairs": used_pairs,
        "unused_pairs": total_pairs - used_pairs,
        "point_degree_hist": dict(sorted(deg_hist.items())),
        "block_intersection_hist": dict(sorted(inter_hist.items())),
    }
    return len(errors) == 0, errors, stats


def build_pg27_minus_5arc():
    """Construct 27 blocks on 52 points from PG(2,7) minus the 5-arc {(1, t, t^2) : t=0..4}."""
    pts = []
    for x in range(7):
        for y in range(7):
            for z in range(7):
                if (x, y, z) == (0, 0, 0):
                    continue
                for c in (x, y, z):
                    if c != 0:
                        inv = pow(c, 5, 7)
                        p = ((x * inv) % 7, (y * inv) % 7, (z * inv) % 7)
                        break
                if p not in pts:
                    pts.append(p)
    assert len(pts) == 57

    lines = []
    for u in pts:
        L = sorted(i for i, p in enumerate(pts) if (u[0] * p[0] + u[1] * p[1] + u[2] * p[2]) % 7 == 0)
        assert len(L) == 8
        lines.append(L)

    arc = {pts.index((1, t, (t * t) % 7)) for t in range(5)}
    for L in lines:
        assert len(arc.intersection(L)) <= 2, "Three collinear points in arc!"

    rem_pts = [i for i in range(57) if i not in arc]
    assert len(rem_pts) == 52
    remap = {old: new for new, old in enumerate(rem_pts)}
    blocks = sorted(sorted(remap[x] for x in L) for L in lines if not arc.intersection(L))
    assert len(blocks) == 27
    return blocks


def run_self_tests(blocks):
    # 1. Valid original
    ok, errs, stats = verify_packing(blocks, expected_b=len(blocks))
    assert ok, f"Valid packing failed: {errs}"

    # 2. Random relabeling + block shuffle
    rng = random.Random(20261220)
    perm = list(range(52))
    rng.shuffle(perm)
    relabeled = [sorted(perm[x] for x in blk) for blk in blocks]
    rng.shuffle(relabeled)
    ok, errs, stats2 = verify_packing(relabeled, expected_b=len(blocks))
    assert ok and stats2 == stats, f"Relabeled packing failed: {errs}"

    # 3. Damaged: wrong block size
    dmg1 = [list(b) for b in blocks]
    dmg1[0] = dmg1[0][:-1]
    ok, _, _ = verify_packing(dmg1)
    assert not ok, "Failed to reject short block"

    # 4. Damaged: duplicate element in block
    dmg2 = [list(b) for b in blocks]
    dmg2[0][1] = dmg2[0][0]
    ok, _, _ = verify_packing(dmg2)
    assert not ok, "Failed to reject duplicate element in block"

    # 5. Damaged: out-of-range label
    dmg3 = [list(b) for b in blocks]
    dmg3[0][0] = 52
    ok, _, _ = verify_packing(dmg3)
    assert not ok, "Failed to reject out-of-range label"

    # 6. Damaged: duplicate block
    dmg4 = [list(b) for b in blocks]
    dmg4.append(list(blocks[0]))
    ok, _, _ = verify_packing(dmg4)
    assert not ok, "Failed to reject duplicate block"

    # 7. Damaged: repeated pair (two blocks share 2 points)
    dmg5 = [list(b) for b in blocks]
    # Replace one point in block 1 with a second point from block 0
    b0, b1 = set(dmg5[0]), set(dmg5[1])
    shared = b0 & b1
    add_pt = next(x for x in b0 if x not in b1)
    drop_pt = next(x for x in b1 if x not in shared)
    dmg5[1] = sorted((b1 - {drop_pt}) | {add_pt})
    ok, _, _ = verify_packing(dmg5)
    assert not ok, "Failed to reject repeated pair / intersection of size 2"

    print("All self-tests (valid, relabeled, 5 damaged variants) PASSED.")


if __name__ == "__main__":
    if len(sys.argv) >= 2 and sys.argv[1] == "--build27":
        blocks = build_pg27_minus_5arc()
        out_path = sys.argv[2] if len(sys.argv) >= 3 else "packing27.json"
        with open(out_path, "w", encoding="utf-8") as f:
            json.dump({"n": 52, "w": 8, "b": len(blocks), "source": "PG(2,7) minus 5-arc {(1,t,t^2):t=0..4}", "blocks": blocks}, f, indent=2)
        ok, errs, stats = verify_packing(blocks, expected_b=27)
        assert ok, errs
        print("Built and verified", out_path, stats)
        run_self_tests(blocks)
    elif len(sys.argv) >= 2:
        with open(sys.argv[1], "r", encoding="utf-8") as f:
            data = json.load(f)
        blocks = data["blocks"] if isinstance(data, dict) else data
        exp = int(sys.argv[2]) if len(sys.argv) >= 3 else None
        ok, errs, stats = verify_packing(blocks, expected_b=exp)
        print(json.dumps({"ok": ok, "errors": errs, "stats": stats}, indent=2))
        if not ok:
            sys.exit(1)
        run_self_tests(blocks)
    else:
        blocks = build_pg27_minus_5arc()
        run_self_tests(blocks)
