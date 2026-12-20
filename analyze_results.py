"""Print search statistics. For two complete tables, require the orbit audit."""
import csv
import os
import sys


def load_csv(path):
    rows = {}
    dups = 0
    with open(path, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            rid = int(row["rep_id"])
            if rid in rows:
                dups += 1
            rows[rid] = {k: (float(v) if k == "secs" else int(v)) for k, v in row.items()}
    return rows, dups


def main():
    s_path = sys.argv[1] if len(sys.argv) >= 2 else (
        "results_all_1270.csv" if os.path.exists("results_all_1270.csv") else "solver_fast/out/results.csv"
    )
    r_path = sys.argv[2] if len(sys.argv) >= 3 else (
        "replay_all_1270.csv" if os.path.exists("replay_all_1270.csv") else "replay/out/replay_results.csv"
    )

    s_rows = None
    if os.path.exists(s_path):
        s_rows, s_dups = load_csv(s_path)
        missing = [i for i in range(1270) if i not in s_rows]
        print(f"=== PRIMARY SOLVER ({s_path}) ===")
        print(f"  Completed reps: {len(s_rows)}/1270 (dups={s_dups}, missing={len(missing)})")
        if s_rows:
            for col in ["patA_c2", "patA_hits10", "patA_hits11", "patBC_c2", "patBC_c3", "patBC_c4",
                        "hits13_22", "hits13_31", "hits14", "found28"]:
                tot = sum(r[col] for r in s_rows.values())
                print(f"  sum({col:12s}) = {tot:,}")
            print(f"  max(compat)      = {max(r['compat'] for r in s_rows.values())}")
            print(f"  max(max_remA)    = {max(r['max_remA'] for r in s_rows.values())}")
            print(f"  max(max_remBC)   = {max(r['max_remBC'] for r in s_rows.values())}")
            print(f"  sum(secs)        = {sum(r['secs'] for r in s_rows.values()):.1f}s "
                  f"(avg {sum(r['secs'] for r in s_rows.values())/len(s_rows):.2f}s/rep)")
            n_patA_orbits = sum(1 for r in s_rows.values() if r["patA_hits10"] + r["patA_hits11"] > 0)
            n_h13_orbits = sum(1 for r in s_rows.values() if r["hits13_22"] + r["hits13_31"] > 0)
            n_h14_orbits = sum(1 for r in s_rows.values() if r["hits14"] > 0)
            print(f"  Orbits with hits: patA={n_patA_orbits}, hits13={n_h13_orbits}, hits14={n_h14_orbits}")
    else:
        print(f"[not found] {s_path}")

    if os.path.exists(r_path):
        r_rows, r_dups = load_csv(r_path)
        missing_r = [i for i in range(1270) if i not in r_rows]
        print(f"\n=== INDEPENDENT REPLAY ({r_path}) ===")
        print(f"  Completed reps: {len(r_rows)}/1270 (dups={r_dups}, missing={len(missing_r)})")
        if r_rows:
            for col in ["patA_hits", "patBC_hits13", "patBC_hits14", "found28"]:
                tot = sum(r[col] for r in r_rows.values())
                print(f"  sum({col:12s}) = {tot:,}")
            print(f"  sum(secs)        = {sum(r['secs'] for r in r_rows.values()):.1f}s "
                  f"(avg {sum(r['secs'] for r in r_rows.values())/len(r_rows):.2f}s/rep)")
            r_patA_orbits = sum(1 for r in r_rows.values() if r["patA_hits"] > 0)
            r_h13_orbits = sum(1 for r in r_rows.values() if r["patBC_hits13"] > 0)
            r_h14_orbits = sum(1 for r in r_rows.values() if r["patBC_hits14"] > 0)
            print(f"  Orbits with hits: patA={r_patA_orbits}, hits13={r_h13_orbits}, hits14={r_h14_orbits}")

        if s_rows is not None and len(s_rows) == 1270 and len(r_rows) == 1270:
            print("\n=== FULL 1,270-ORBIT GLOBAL CROSS-CHECK ===")
            assert sum(r["found28"] for r in s_rows.values()) == 0
            assert sum(r["found28"] for r in r_rows.values()) == 0
            s_h14 = sum(r["hits14"] for r in s_rows.values())
            r_h14 = sum(r["patBC_hits14"] for r in r_rows.values())
            s_h13 = sum(r["hits13_22"] + r["hits13_31"] for r in s_rows.values())
            r_h13 = sum(r["patBC_hits13"] for r in r_rows.values())
            print(f"  found28: primary=0, replay=0 [EXACT MATCH]")
            print(f"  Orbits with patA  : primary={n_patA_orbits}, replay={r_patA_orbits}")
            print(f"  Orbits with hits13: primary={n_h13_orbits}, replay={r_h13_orbits}")
            print(f"  Orbits with hits14: primary={n_h14_orbits}, replay={r_h14_orbits}")
            print(f"  Total hits13      : primary={s_h13:,}, replay={r_h13:,}")
            print(f"  Total hits14      : primary={s_h14:,}, replay={r_h14:,}")
            assert n_patA_orbits == r_patA_orbits, "Orbit count mismatch on patA!"
            assert n_h13_orbits == r_h13_orbits, "Orbit count mismatch on hits13!"
            assert n_h14_orbits == r_h14_orbits, "Orbit count mismatch on hits14!"
            from orbit_audit import read_rows, compare, grid_orbits
            compare(read_rows(s_path),read_rows(r_path,True),grid_orbits())
            print("  All mapped cases agree.")
        else:
            print("  Incomplete data. Full cross-check skipped.")


if __name__ == "__main__":
    main()
