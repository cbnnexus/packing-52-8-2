#!/usr/bin/env python3
"""Self-contained independent Python verifier for every surviving 26-/27-block core logged in cores.txt.
Checks for every unique logged core across one or more cores.txt files:
1. Reconstructs the full 26- or 27-block family on 52 points and strictly verifies it with check.py.
2. Exhaustively scans all 40,272 full rows (generated independently here) to confirm ZERO valid
   1-block (from 27-block cores) or 2-block (from 26-block cores) extensions to 28 blocks exist.
"""
import os
import sys
from itertools import combinations, permutations, product
from check import verify_packing


def generate_all_full_rows():
    rows = []
    for k in range(1, 5):
        for r_sel in combinations(range(4), k):
            r_rem = [r for r in range(4) if r not in r_sel]
            for c_sel in combinations(range(4), k):
                c_rem = [c for c in range(4) if c not in c_sel]
                for perm in permutations(c_sel):
                    gm = 0
                    for r, c in zip(r_sel, perm):
                        gm |= 1 << (4 * r + c)
                    h_opts = [sum(1 << (16 + 3 * r + t) for r, t in zip(r_rem, tup))
                              for tup in product(range(3), repeat=4 - k)]
                    v_opts = [sum(1 << (28 + 3 * c + t) for c, t in zip(c_rem, tup))
                              for tup in product(range(3), repeat=4 - k)]
                    u_opts = [sum(1 << (40 + u) for u in tup)
                              for tup in combinations(range(4), k - 1)]
                    for hm in h_opts:
                        gh = gm | hm
                        for vm in v_opts:
                            ghv = gh | vm
                            for um in u_opts:
                                rows.append(ghv | um)
    assert len(rows) == 40272 and len(set(rows)) == 40272
    return rows


def build_base_blocks():
    blks = [list(range(44, 52))]
    for r in range(4):
        blks.append(sorted([44] + [4 * r + c for c in range(4)] + [16 + 3 * r + t for t in range(3)]))
    for c in range(4):
        blks.append(sorted([45] + [4 * r + c for r in range(4)] + [28 + 3 * c + t for t in range(3)]))
    return blks


def mask_to_list(m, extra_pt):
    return sorted([p for p in range(44) if (m >> p) & 1] + [extra_pt])


def main():
    paths = sys.argv[1:] if len(sys.argv) > 1 else ["solver_fast/out/cores.txt"]
    existing = [p for p in paths if os.path.exists(p)]
    if not existing:
        print(f"No cores files found in {paths}")
        return
    all_rows = generate_all_full_rows()
    base_blks = build_base_blocks()
    seen_cores = set()
    n_lines = 0
    n_26 = 0
    n_27 = 0
    n_ext28 = 0

    for path in existing:
        with open(path, "r", encoding="utf-8") as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                n_lines += 1
                parts = [p.strip() for p in line.split("|")]
                tag = parts[0]
                classes = [[int(x, 16) for x in p.split()] for p in parts[1:]]
                assert len(classes) == 6
                key = tuple(sorted(tuple(sorted(c)) for c in classes))
                if key in seen_cores:
                    continue
                seen_cores.add(key)

                blks = list(base_blks)
                for ci, cls in enumerate(classes):
                    for m in cls:
                        blks.append(mask_to_list(m, 46 + ci))
                ok, errs, _ = verify_packing(blks, expected_b=len(blks))
                assert ok, f"Invalid logged core {tag}: {errs}"

                if len(blks) == 28:
                    n_ext28 += 1
                    print(f"!!! DIRECT 28-BLOCK PACKING IN CORES: {tag} !!!")
                elif len(blks) == 27:
                    n_27 += 1
                    for t in range(1, 6):
                        if len(classes[t]) >= 4:
                            continue
                        forb = 0
                        for r in classes[t]:
                            forb |= r
                        others = [r for ci in range(6) if ci != t for r in classes[ci]]
                        for R in all_rows:
                            if R & forb:
                                continue
                            if all((R & o).bit_count() <= 1 for o in others):
                                n_ext28 += 1
                                print(f"!!! EXTENSIBLE 27-CORE FOUND: {tag} class {t} !!!")
                elif len(blks) == 26:
                    n_26 += 1
                    sz2 = [ci for ci in range(1, 6) if len(classes[ci]) == 2]
                    sz1 = [ci for ci in range(1, 6) if len(classes[ci]) == 1]
                    if len(sz2) == 2:
                        t1, t2 = sz2
                        def cands(t):
                            forb = 0
                            for r in classes[t]:
                                forb |= r
                            others = [r for ci in range(6) if ci != t for r in classes[ci]]
                            return [R for R in all_rows if (R & forb) == 0 and all((R & o).bit_count() <= 1 for o in others)]
                        c1 = cands(t1)
                        if c1:
                            c2 = cands(t2)
                            for s1 in c1:
                                for s2 in c2:
                                    if (s1 & s2).bit_count() <= 1:
                                        n_ext28 += 1
                                        print(f"!!! EXTENSIBLE 26-CORE (2,2) FOUND: {tag} !!!")
                    elif len(sz1) == 1:
                        t = sz1[0]
                        forb = classes[t][0]
                        others = [r for ci in range(6) if ci != t for r in classes[ci]]
                        c = [R for R in all_rows if (R & forb) == 0 and all((R & o).bit_count() <= 1 for o in others)]
                        for i in range(len(c)):
                            for j in range(i + 1, len(c)):
                                if (c[i] & c[j]) == 0:
                                    n_ext28 += 1
                                    print(f"!!! EXTENSIBLE 26-CORE (3,1) FOUND: {tag} !!!")
                    else:
                        raise AssertionError(f"Unexpected 26-core class sizes {[len(c) for c in classes]} in {tag}")
                else:
                    raise AssertionError(f"Unexpected core size {len(blks)} in {tag}")

    print(f"Verified {len(seen_cores)} unique cores ({n_lines} raw entries across {len(existing)} file(s)): "
          f"{n_26} of size 26, {n_27} of size 27. Extensible to 28: {n_ext28}.")
    assert n_ext28 == 0


if __name__ == "__main__":
    main()
