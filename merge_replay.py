"""Merge replay tables, rejecting conflicting rows. Use orbit_audit.py to
test full coverage and compare against the primary search.
"""
import csv
import os
import sys

INT_COLS = ["patA_hits", "patBC_hits13", "patBC_hits14", "found28"]
ALL_COLS = ["rep_id"] + INT_COLS + ["secs"]


def load_replay(path):
    rows = {}
    with open(path, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            rid = int(row["rep_id"])
            if rid not in range(1270) or None in row or rid in rows:
                raise ValueError(f"Bad or repeated ID {rid} in {path}")
            rec = {"rep_id": rid, "secs": float(row["secs"])}
            for c in INT_COLS:
                rec[c] = int(row[c])
            rows[rid] = rec
    return rows


def main():
    out_csv = sys.argv[1] if len(sys.argv) >= 2 else "replay_all_1270.csv"
    in_csvs = sys.argv[2:] if len(sys.argv) >= 3 else [
        "replay/out/replay_results.csv",
        "replay_part2/out/replay_results.csv",
    ]
    merged = {}
    overlaps = 0
    for p in in_csvs:
        if not os.path.exists(p):
            raise FileNotFoundError(p)
        rows = load_replay(p)
        print(f"[loaded] {p}: {len(rows)} unique reps")
        for rid, rec in rows.items():
            if rid in merged:
                overlaps += 1
                for c in INT_COLS:
                    if merged[rid][c] != rec[c]:
                        raise ValueError(f"Mismatch rep {rid} col {c}: {merged[rid][c]} vs {rec[c]}")
            else:
                merged[rid] = rec

    if len(merged) != 1270 and os.path.basename(out_csv) == "replay_all_1270.csv":
        raise ValueError(f"Only {len(merged)} replay rows. Use replay_partial.csv for a checkpoint.")
    with open(out_csv, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=ALL_COLS)
        w.writeheader()
        for rid in sorted(merged.keys()):
            w.writerow(merged[rid])

    missing = [i for i in range(1270) if i not in merged]
    print(f"\n=== MERGED REPLAY ({out_csv}) ===")
    print(f"  Completed: {len(merged)}/1270 | Missing: {len(missing)} | Overlaps verified: {overlaps}")
    if missing:
        print(f"  Missing sample: {missing[:20]}")
    if merged:
        for c in INT_COLS:
            print(f"  sum({c:12s}) = {sum(r[c] for r in merged.values()):,}")
        print(f"  sum(secs)        = {sum(r['secs'] for r in merged.values()):.1f}s "
              f"(avg {sum(r['secs'] for r in merged.values())/len(merged):.2f}s/rep)")


if __name__ == "__main__":
    main()
