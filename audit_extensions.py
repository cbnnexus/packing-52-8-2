"""Reconstruct C22 cores from productive prefixes or read primary logs.
Audit all extensions via cliques of unused pairs without any grid restriction.
"""
from collections import Counter
from itertools import combinations
import argparse
from orbit_audit import grid_orbits, read_rows, require
from verify_cores import generate_all_full_rows


H = [15<<(4*i) | 7<<(16+3*i) for i in range(4)]
V = [0x1111<<i | 7<<(28+3*i) for i in range(4)]


def bits(x):
    while x:
        yield x & -x
        x &= x-1


def cliques(adj, pool, need):
    if need==0:
        yield 0
        return
    while pool.bit_count()>=need:
        p = pool & -pool
        pool ^= p
        for rest in cliques(adj, pool & adj[p], need-1):
            yield p | rest


def graph(classes):
    anchor = 255 << 44
    blocks = [anchor] + [row | (1<<(44+i)) for i,c in enumerate(classes) for row in c]
    require(all(b.bit_count()==8 and b.bit_length()<=52 and b>0 for b in blocks), "labels/size")
    require(all((x&y).bit_count()==1 for x,y in combinations(blocks,2)), "block intersection")
    adj = {1<<i:(1<<52)-1 for i in range(52)}
    for b in blocks:
        for p in bits(b):
            adj[p] &= ~b
    return adj


def lift(masks):
    # Assign each required private point from its pool in increasing order.
    free = [(7 << (16+3*i)) for i in range(8)] + [15 << 40]
    rows = []
    for m in masks:
        r = m
        for i in [j for j,g in enumerate(H+V) if not g&m]+[8]*(m.bit_count()-1):
            p = free[i] & -free[i]
            require(p!=0, "private pool exhausted")
            r |= p
            free[i] ^= p
        rows.append(r)
    return tuple(rows)


def from_logs(paths):
    for path in paths:
        with open(path) as f:
            for line in f:
                if '_pC22' not in line:
                    continue
                tag,*rest = line.strip().split('|')
                idx = int(tag.strip().removeprefix('rep').removesuffix('_pC22'))
                yield idx,[tuple(sorted(int(x,16) for x in s.split())) for s in rest]


def from_prefixes(path, primary, first):
    # Index the catalogue by point, using one bit per full row.
    catalogue = sorted(generate_all_full_rows())
    require(len(catalogue)==len(set(catalogue))==40272, 'catalogue')
    have = {1<<i:0 for i in range(44)}
    for j,r in enumerate(catalogue):
        require(r.bit_count()==7 and all((r&g).bit_count()==1 for g in H+V),'full row')
        for p in bits(r):
            have[p] |= 1<<j

    def meet(r):
        once = multiple = 0
        for p in bits(r):
            multiple |= once & have[p]
            once |= have[p]
        return once & ~multiple

    initial = {}
    for i,c in enumerate(first):
        pool = (1<<40272)-1
        for r in c:
            pool &= meet(r)
        require(pool.bit_count()==primary[i]['compat'],f'initial pool {i}')
        initial[i] = pool
    with open(path) as f:
        for line in f:
            k,*data = line.split()
            i = int(k)
            require(i in initial and len(data)==9, 'bad prefix')
            rows = [int(x,16) for x in data]
            triples = [tuple(rows[j:j+3]) for j in range(0,9,3)]
            graph([H,V,first[i]]+triples)
            pool = initial[i]
            for r in rows:
                pool &= meet(r)
            available = [catalogue[p.bit_length()-1] for p in bits(pool)]
            pairs = [(a,b) for a,b in combinations(available,2) if not a&b]
            productive = False
            for a,b in combinations(pairs,2):
                if all((x&y).bit_count()==1 for x in a for y in b):
                    productive = True
                    yield i,[first[i]]+triples+[a,b]
            require(productive, 'unproductive prefix')


def check(cores, primary, first):
    hist, counts, seen, prefixes = Counter(),Counter(),set(),set()
    for idx,cs in cores:
        require(list(map(len,cs))==[4,3,3,3,2,2], 'shape')
        require(all(0<x<1<<44 for c in cs for x in c), 'outside labels')
        require(idx in primary and sorted(cs[0])==sorted(first[idx]), 'wrong orbit')
        key = (idx,tuple(sorted(tuple(sorted(c)) for c in cs)))
        if key in seen:
            continue
        classes = [H,V]+cs
        adj = graph(classes)
        if not seen:
            # Delete one row from each short class. Both must be recoverable together.
            sub = graph(classes[:-2]+[c[1:] for c in classes[-2:]])
            for i in (6,7):
                require(classes[i][0] in cliques(sub,sub[1<<(44+i)],7), 'positive control')
            require((classes[6][0]&classes[7][0]).bit_count()==1, 'control pair')
        seen.add(key)
        prefixes.add((idx,tuple(x for c in cs[1:4] for x in c)))
        counts[idx]+=1
        u,v = [list(cliques(adj,adj[1<<p],7)) for p in (50,51)]
        hist[tuple(sorted((len(u),len(v))))]+=1
        for x in u:
            for y in v:
                require((x&y).bit_count()>1, f"possible 28 at {idx}: {x} {y}")
    expected = {i:row['hits13_22'] for i,row in primary.items() if row['hits13_22']}
    require(len(primary)==1270 and dict(counts)==expected and len(seen)==22433, 'incomplete cores')
    require(len(prefixes)==1579 and hist=={(0,0):1082,(0,1):615,(0,2):20736}, 'audit mismatch')
    print(len(prefixes),'prefixes,',len(seen),'distinct C22 cores in',len(counts),'orbits. No split extension.')
    print('Candidate counts for the two slots, unordered:',sorted(hist.items()))
    return seen,prefixes


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--primary',default='results_all_1270.csv')
    ap.add_argument('--prefixes',default='prefixes.txt')
    ap.add_argument('--logs',nargs='+',help='also check the raw logs')
    args = ap.parse_args()
    primary = read_rows(args.primary)
    first = [lift(t) for j,t,r,n in grid_orbits()]
    generated,prefixes = check(from_prefixes(args.prefixes,primary,first),primary,first)
    if args.logs:
        logged,raw = check(from_logs(args.logs),primary,first)
        require(logged==generated and raw==prefixes, 'log and prefix sets differ')
        print("Identical sets of prefixes and cores.")
