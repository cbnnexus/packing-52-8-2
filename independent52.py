"""Independent incidence check and finite arithmetic for the 52-point packing."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from copy import deepcopy
import json

def require(ok, message):
    if not ok:
        raise ValueError(message)

def unique(fields):
    require(len(dict(fields)) == len(fields), "duplicate JSON key")
    return dict(fields)

def packing(data):
    require(type(data) is dict, "object")
    for name, val in zip(('n','b','w'), (52,27,8)):
        require(type(data.get(name)) is int and data[name] == val, name)
    B = data['blocks']
    require(type(B) is list and len(B) == 27, "block count")
    for row in B:
        require(type(row) is list and len(row) == 8, "weight")
        require(all(type(x) is int and 0 <= x < 52 for x in row), "label")
        require(len(set(row)) == 8, "duplicate point")
    require(len(set(map(frozenset,B))) == 27, "duplicate block")
    # Read incidence in both directions. Zero point columns are permitted.
    columns = [sum(1 << j for j, row in enumerate(B) if i in row) for i in range(52)]
    pairs = Counter((a & b).bit_count() for a,b in combinations(columns,2))
    words = [sum(1 << i for i in row) for row in B]
    distances = Counter((a ^ b).bit_count() for a,b in combinations(words,2))
    intersections = Counter(len(set(a).intersection(b)) for a,b in combinations(B,2))
    require(pairs == {0:570,1:756}, "point pairs")
    require(sum(distances.values()) == 351 and min(distances) >= 14, "distance")
    require(sum(intersections.values()) == 351 and max(intersections) <= 1, "overlap")
    require({16-2*k:v for k,v in intersections.items()} == distances, "inconsistency")
    return pairs, distances, intersections, Counter(m.bit_count() for m in columns)

def tests():
    data = json.loads(Path("packing27.json").read_text(), object_pairs_hook=unique)
    truth = packing(data)
    alt = deepcopy(data)
    alt['blocks'] = [[(31*x+3)%52 for x in reversed(r)] for r in reversed(data['blocks'])]
    require(packing(alt) == truth, "permutation")
    def reject(d):
        try:
            packing(d)
        except ValueError:
            return
        raise RuntimeError("accepted damaged data")
    for value in [False,0.0,-1,52,1]:
        d = deepcopy(data)
        d['blocks'][0][0] = value
        reject(d)
    for new in [data['blocks'][0][1:], data['blocks'][1][::-1],
                [0,38,2,3,4,5,6,7]]:
        d = deepcopy(data)
        d['blocks'][0] = new
        reject(d)
    reject(dict(data,blocks=data['blocks'][:-1]))
    reject(dict(data,n=53))
    print('pairs, distances, intersections, degrees:', *truth)
    print('relabel and 10 corruptions passed')

def profiles(b):
    # For degree r the excess above 4r-10 is (r-4)(r-5)/2.
    # Also 7r <= 51. Charge excess to the available disjoint edges.
    cap = b*(b-1)//2 - 4*8*b + 10*52
    if cap < 0:
        return
    other = (0,1,2,3,6,7)
    cost = [(r-4)*(r-5)//2 for r in other]
    for nums in product(*(range(1+cap//c) for c in cost)):
        left = cap - sum(c*n for c,n in zip(cost,nums))
        t = 52 - sum(nums)
        fives = 8*b - sum(r*n for r,n in zip(other,nums)) - 4*t
        if left >= 0 and 0 <= fives <= t:
            yield (nums[3], t-fives, fives, nums[4], left)

# Rows here are read as DATA. No modules from either search are imported.
def extensions(blocks, anchor):
    # A proposed block is valid iff the lists of old blocks containing its
    # points are pairwise disjoint. Cover every old block or mark it missed.
    # At most two can be missed by a member of a 28-block family.
    inc = [sum(1<<j for j,b in enumerate(blocks) if b>>x & 1) for x in range(52)]
    choices = [[inc[x] for x in range(52) if b>>x & 1 and not inc[x]&inc[anchor]]
               for b in blocks]
    # Each point must be in the core for this recursion (checked on data).
    require(all(inc), "isolated point in core")
    order = sorted(range(len(blocks)),key=lambda i:len(choices[i]))
    def solve(t, used, need, skips):
        if not need:
            return int(len(blocks)-used.bit_count() <= skips)
        if len(blocks)-used.bit_count() < need:
            return 0
        while used>>order[t]&1:
            t += 1
        i = order[t]
        ans = solve(t+1,used|(1<<i),need,skips-1) if skips else 0
        for m in choices[i]:
            if not m & used:
                ans += solve(t+1,used|m,need-1,skips)
        return ans
    return solve(0,inc[anchor],7,2)

def grid():
    fixed = [(255 << 44)]
    for i in range(4):
        fixed.extend([(1<<44) | (15<<(4*i)) | (7<<(16+3*i)),
                      (1<<45) | (0x1111<<i) | (7<<(28+3*i))])
    return fixed

def read_logs(paths):
    lines = set()
    repeats = 0
    for path in paths:
        local = set()
        with open(path) as log:
            for line in log:
                lab,*sections = line.strip().split(" | ")
                if not lab.endswith('_pC22'):
                    continue
                require(line not in local, "duplicate within file")
                local.add(line)
                if line in lines:
                    repeats += 1
                    continue
                lines.add(line)
                idx = int(lab[3:-5])
                groups = [tuple(sorted(int(r,16) for r in s.split())) for s in sections]
                yield idx,groups
    print("Identical lines across logs:", repeats)

def covers(rows):
    """Select seven points hitting each of 21 seven-sets exactly once."""
    masks = [sum(1<<i for i,r in enumerate(rows) if r>>x & 1) for x in range(44)]
    free = [1<<x for x,m in enumerate(masks) if not m]
    through = [[(1<<x,m) for x,m in enumerate(masks) if m>>i & 1]
               for i in range(len(rows))]
    def rec(left,need,row):
        if not left:
            for more in combinations(free,need):
                yield row | sum(more)
        elif need:
            i = (left & -left).bit_length()-1
            for p,m in through[i]:
                if m & left == m:
                    yield from rec(left^m,need-1,row | p)
    yield from rec((1<<len(rows))-1,7,0)

def rebuild():
    seeds = {}
    for line in Path('seeds.txt').read_text().splitlines():
        i,*c = line.split()
        require(int(i) not in seeds, 'duplicate seed')
        seeds[int(i)] = tuple(sorted(int(m,16) for m in c))
    base = [m & ((1<<44)-1) for m in grid()[1:]]
    prefixes = Path('prefixes.txt').read_text().splitlines()
    require(len(seeds)==120 and len(prefixes)==1579,'input lengths')
    for line in prefixes:
        idx,*data = line.split()
        idx = int(idx)
        rows = [int(m,16) for m in data]
        require(len(rows)==9,'prefix length')
        leading = [seeds[idx]]+[tuple(sorted(rows[i:i+3])) for i in (0,3,6)]
        choices = sorted(covers(base + list(seeds[idx]) + rows))
        pairs = [(x,y) for x,y in combinations(choices,2) if not x & y]
        found = False
        for u,v in combinations(pairs,2):
            if all((a&b).bit_count()==1 for a in u for b in v):
                found = True
                yield idx,leading+[u,v]
        require(found,'unproductive prefix')

def audit(paths,primary):
    import csv
    fixed = grid()
    # Remove each of the 27 blocks of the known construction in turn.
    rows = [sum(1<<i for i in row) for row in json.loads(Path("packing27.json").read_text())["blocks"]]
    for j,b in enumerate(rows):
        require(extensions(rows[:j]+rows[j+1:],(b & -b).bit_length()-1)>0, "control")
    counts, hist, seen, seeds = Counter(), Counter(), set(), {}
    for idx,groups in rebuild():
        require(list(map(len,groups))==[4,3,3,3,2,2], "shape")
        require(seeds.setdefault(idx,groups[0])==groups[0], "seed")
        key = idx,tuple(sorted(groups))
        require(key not in seen, "repeated core")
        seen.add(key)
        counts[idx] += 1
        blocks = fixed.copy()
        for j,g in enumerate(groups):
            for mask in g:
                require(0<mask<1<<44 and mask.bit_count()==7, "bad row")
                blocks.append(mask | (1 << (46+j)))
        require(all((a&b).bit_count()==1 for a,b in combinations(blocks,2)), "invalid core")
        counts2 = sorted(extensions(blocks,x) for x in (50,51))
        require(counts2[0]==0, "both slots open")
        hist[tuple(counts2)] += 1
    with open(primary) as file:
        table = list(csv.DictReader(file))
    require(sorted(int(r['rep_id']) for r in table)==list(range(1270)), "primary IDs")
    require(counts == Counter({int(r["rep_id"]):int(r["hits13_22"]) for r in table}), "counts")
    require(len(seen)==22433 and len(seeds)==120, "totals")
    require(hist=={(0,0):1082,(0,1):21351}, "extension counts")
    if paths:
        logged = [(i,tuple(sorted(gs))) for i,gs in read_logs(paths)]
        require(len(logged)==len(seen) and set(logged)==seen, "log mismatch")
        print("Reconstructed cores match raw logs exactly")
    print("27 removal controls. C22 by extension counts (at most two misses):",hist)

def burnside():
    """Count orbits without creating or comparing any canonical tuples."""
    from itertools import permutations
    axes = [15<<(4*i) for i in range(4)] + [0x1111<<i for i in range(4)]
    matches = {m for m in range(1,65536) if m.bit_count()<=4
               and all((m & a).bit_count()<=1 for a in axes)}
    require(len(matches)==208, "matching count")
    # Enumerate every symmetry, so no conjugacy type classification is needed.
    def fixed(perm):
        image = [1 << j for j in perm]
        unseen = matches.copy()
        packs = [Counter() for i in range(5)]
        packs[0][0] = 1
        while unseen:
            # A fixed unordered collection must take whole cycles of matchings.
            a = next(iter(unseen))
            mask = length = demand = 0
            while a in unseen:
                unseen.remove(a)
                length += 1
                demand += a.bit_count()
                mask |= a
                a = sum(image[i] for i in range(16) if a>>i & 1)
            if length>4 or demand>8 or mask.bit_count()!=demand:
                continue
            for j in range(4,length-1,-1):
                for occupied, count in packs[j-length].items():
                    if not occupied & mask and occupied.bit_count()+demand <= 4+j:
                        packs[j][occupied | mask] += count
        return sum(n for m,n in packs[4].items() if all(m & a for a in axes))
    group = {tuple(u*i+v*j for i in p for j in q)
             for p,q in product(permutations(range(4)),repeat=2)
             for u,v in [(4,1),(1,4)]}
    require(len(group)==1152, "group size")
    histogram = Counter(fixed(g) for g in group)
    total = sum(n*k for n,k in histogram.items())
    require(histogram[1276986]==1 and total==1152*1270, "Burnside")
    print("Fixed-set sum",total,"over",len(group),"actions. Orbits",total//len(group))

if __name__ == "__main__":
    import sys
    tests()
    require(not list(profiles(29)), "29")
    cases = sorted(profiles(28))
    require(len(cases)==6,"28")
    print("n3,n4,n5,n6,disjoint:",cases)
    burnside()
    audit(sys.argv[2:],sys.argv[1] if len(sys.argv)>1 else 'results_all_1270.csv')
