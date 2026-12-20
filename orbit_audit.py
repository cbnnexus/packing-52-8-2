"""Reconstruct both numbering systems by growing unordered matching sets.
Run with the two result CSVs.  Use --partial for a checkpoint only.
"""
import argparse
import csv
from itertools import combinations, permutations, product
from collections import Counter


def require(test, reason):
    if not test:
        raise ValueError(reason)


def grid_orbits():
    # Sorting by (size, row subset, column subset, permutation) gives the
    # primary program's IDs. Sorting by cell mask gives the replay's IDs.
    cells = {}
    for k in range(1, 5):
        for rr in combinations(range(4), k):
            for cc in permutations(range(4), k):
                bits = tuple(4*r+c for r,c in zip(rr,cc))
                mask = sum(1 << b for b in bits)
                cells[mask] = (k, sum(1<<i for i in rr), sum(1<<i for i in cc), cc)
    masks = sorted(cells, key=cells.get)
    rank = {m:i for i,m in enumerate(masks)}
    require(len(rank)==208, "matching catalogue")
    groups = []
    for p,q in product(permutations(range(4)), repeat=2):
        for a,b in [(4,1),(1,4)]:
            perm = [1 << (a*r+b*c) for r in p for c in q]
            groups.append([rank[sum(perm[i] for i in range(16) if m>>i&1)] for m in masks])
    require(len(set(map(tuple,groups)))==1152, "grid group")
    # Every feasible child has some parent in the previous layer up to
    # relabeling. Extend each parent by EVERY possible new matching.
    parents = [()]
    for depth in range(1,5):
        pending = set()
        for parent in parents:
            used = sum(masks[i] for i in parent)
            for i, mask in enumerate(masks):
                if used & mask or (used | mask).bit_count() > 4+depth:
                    continue
                t = tuple(sorted(parent+(i,)))
                if depth==4:
                    a,b,c,d = [cells[masks[j]] for j in t]
                    if any((a[z]|b[z]|c[z]|d[z]) != 15 for z in (1,2)):
                        continue
                pending.add(t)
        parents = []
        pairs = []
        while pending:
            t = pending.pop()
            orbit = {tuple(sorted(g[j] for j in t)) for g in groups}
            pending.difference_update(orbit)
            parents.append(min(orbit))
            if depth==4:
                raw = min(tuple(sorted(masks[j] for j in img)) for img in orbit)
                pairs.append((min(orbit),raw,len(orbit)))
    pairs.sort()
    replay_ids = {t:i for i,t in enumerate(sorted(r for _,r,_ in pairs))}
    require(len(pairs)==len(replay_ids)==1270, "orbit count")
    require(sum(n for _,_,n in pairs)==1276986, "orbit size sum")
    return [(replay_ids[r],tuple(masks[i] for i in t),r,n) for t,r,n in pairs]


def read_rows(path, replay=False):
    need = (['patA_hits','patBC_hits13','patBC_hits14'] if replay else
            ['compat','patA_hits10','patA_hits11','hits13_22','hits13_31','hits14'])
    with open(path, newline='', encoding='utf-8-sig') as f:
        result = {}
        for row in csv.DictReader(f):
            idx = int(row['rep_id'])
            require(idx in range(1270) and idx not in result, f"bad or duplicate ID {idx}")
            result[idx] = {k:int(row[k]) for k in need+['found28']}
            require(min(result[idx].values())>=0 and result[idx]['found28']==0, f"bad counts at {idx}")
    return result


def compare(primary, replay, orbits, partial=False):
    require(len(primary)==1270, "incomplete primary")
    require(len(replay)==1270 or (partial and replay), "incomplete replay")
    counts = Counter()
    for i,(j,_,_,_) in enumerate(orbits):
        if j not in replay:
            continue
        a,b = primary[i],replay[j]
        label = f"primary {i}, replay {j}"
        require(a['found28']==b['found28']==0, f"{label}: 28-block hit")
        require(a['patA_hits11']==0, f"{label}: A11")
        # The primary labels equal-size trailing classes in A, giving
        # 2!*2!=4 or 3!=6 orders. Check compatibility with these weights.
        r = b['patA_hits']
        n31, rem = divmod(a['patA_hits10']-4*r,2)
        require(rem==0 and 0<=n31<=r, f"{label}: A10")
        require(n31==0, f"{label}: unexpected A31 multiplicity")
        counts['A31'] += n31
        counts['A22'] += r-n31
        require(a['hits13_22']+a['hits13_31']==b['patBC_hits13'], f"{label}: C")
        require(a['hits14']==b['patBC_hits14'], f"{label}: B")
        counts['C'] += b['patBC_hits13']
        counts['B'] += b['patBC_hits14']
    print(f"{len(replay)}/1270 mapped cases agree (primary 147 = replay {orbits[147][0]}).")
    print("Reconciled counts", dict(counts))
    if len(replay)==1270:
        require(dict(counts)==dict(A31=0,A22=72,C=33333,B=7088), "unexpected totals")
    if len(replay)<1270:
        print("PARTIAL ONLY")


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('primary')
    parser.add_argument('replay')
    parser.add_argument('--partial',action='store_true')
    args = parser.parse_args()
    compare(read_rows(args.primary), read_rows(args.replay,True), grid_orbits(),args.partial)
