"""Check the finite arithmetic in Sections 1-4. Run without -O.
The incidence arguments and completeness proof are given in PROOF.md.
"""
import json
import math
from itertools import combinations, combinations_with_replacement, product
from check import verify_packing


def enumerate_degree_distributions(n, b, w):
    """Exact recursive enumeration of ALL nondecreasing nonnegative degree sequences
    (r_1 <= ... <= r_n) with sum r_i = b*w and sum C(r_i, 2) <= C(b, 2)."""
    target_sum = b * w
    max_pairs = math.comb(b, 2)
    results = []

    def min_remaining_pairs(rem_n, rem_s, min_r):
        if rem_n == 0:
            return 0 if rem_s == 0 else max_pairs + 1
        if rem_s < rem_n * min_r:
            return max_pairs + 1
        q, r = divmod(rem_s, rem_n)
        return r * math.comb(q + 1, 2) + (rem_n - r) * math.comb(q, 2)

    def dfs(min_r, rem_n, rem_s, cur_pairs, counts):
        if cur_pairs + min_remaining_pairs(rem_n, rem_s, min_r) > max_pairs:
            return
        if rem_n == 0:
            if rem_s == 0:
                results.append((dict(counts), max_pairs - cur_pairs))
            return
        max_r = rem_s // rem_n  # since nondecreasing, next value <= average of remaining
        # Actually next value r can be at most rem_s // rem_n
        for r in range(min_r, max_r + 1):
            p = math.comb(r, 2)
            # Choose multiplicity m >= 1 of degree r
            for m in range(1, rem_n + 1):
                if m * r > rem_s:
                    break
                if cur_pairs + m * p > max_pairs:
                    break
                counts[r] = m
                dfs(r + 1, rem_n - m, rem_s - m * r, cur_pairs + m * p, counts)
            counts.pop(r, None)

    dfs(0, n, target_sum, 0, {})
    return results


def check_b29_and_b28():
    res29 = enumerate_degree_distributions(52, 29, 8)
    assert res29 == [], f"Expected 0 distributions at b=29, got {res29}"
    print("[OK] b=29: exact unrestricted enumeration finds 0 feasible degree distributions (min pairs 408 > 406).")

    res28 = enumerate_degree_distributions(52, 28, 8)
    assert len(res28) == 6, f"Expected 6 distributions at b=28, got {len(res28)}: {res28}"
    expected = {
        ((4, 36), (5, 16)): 2,
        ((4, 37), (5, 14), (6, 1)): 1,
        ((4, 38), (5, 12), (6, 2)): 0,
        ((3, 1), (4, 34), (5, 17)): 1,
        ((3, 1), (4, 35), (5, 15), (6, 1)): 0,
        ((3, 2), (4, 32), (5, 18)): 0,
    }
    found = {tuple(sorted(c.items())): e for c, e in res28}
    assert found == expected, f"Mismatch: {found} vs {expected}"
    print("[OK] b=28: exact unrestricted enumeration (allowing r=0..28) finds EXACTLY 6 distributions:")
    for k, e in sorted(found.items()):
        print(f"       {dict(k)}, e={e}")



def check_six():
    # Only n3, n5, n6, e for the three lines admitting a six.
    for n3,n5,n6,e in [(0,14,1,1),(0,12,2,0),(1,15,1,0)]:
        for D in range(e+1):
            options = [deg for deg in combinations_with_replacement(range(3,7),9)
                       if deg.count(6)==n6-1 and deg.count(3)<=n3 and sum(deg)==44+D]
            assert len(options)==1
            O = options[0]
            if D:
                assert D==1 and O==(5,)*9 and 2+D>3-1
                continue
            assert O.count(4)>=1 and n5-O.count(5)==6+n3
            for h,t in product(range(e+1),range(n6)):
                assert 12-h-2*t > n5-O.count(5)+4-t
    print('[OK] Section 3 outside-degree multisets and bounds at a four')


def check_anchor():
    # Classes 0..2 are large. Each endpoint belongs to one of the eight
    # classes. Adjacent endpoints cannot be in the same class.
    for n3,edges in [(2,[]),(1,[(0,1)]),(0,[(0,1),(1,2)]),(0,[(0,1),(2,3)])]:
        endpoints = set(i for edge in edges for i in edge)
        candidates = 28-len(endpoints)-3*n3
        # Only the one-edge case can have endpoints on a degree-three point.
        cost = sum(3-sum(i in edge for edge in edges) for i in endpoints)
        cost += int(n3==1)
        bound = 4*cost//candidates
        assert bound == int(len(endpoints)==4)
        for labels in product(range(8), repeat=len(endpoints)):
            if sum(c<3 for c in labels)>bound or any(labels[i]==labels[j] for i,j in edges):
                continue
            # Include arbitrary additional blocks, one per small class with room.
            options = [(i,c) for i,c in enumerate(labels) if c>=3]
            options += [(None,c) for c in range(3,8) if labels.count(c)<3]
            assert any(a!=b and all(i in edge or j in edge for edge in edges)
                       for (i,a),(j,b) in combinations(options,2))
    print('[OK] Section 4 anchor bounds and endpoint placements')
    assert sum(math.comb(4,k)**2 * math.factorial(k) for k in range(1,5))==208
    assert sum(math.comb(4,k)**2 * math.factorial(k)*3**(8-2*k)*math.comb(4,k-1)
               for k in range(1,5))==40272
    print('[OK] 208 matchings and 40,272 full rows by formula')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions for these checks')
    check_b29_and_b28()
    check_six()
    check_anchor()
    from check import build_pg27_minus_5arc
    with open('packing27.json', encoding='utf-8') as f:
        blocks = json.load(f)['blocks']
    assert sorted(map(sorted,blocks))==sorted(map(sorted,build_pg27_minus_5arc()))
    ok,errors,stats=verify_packing(blocks, expected_b=27)
    assert ok,errors
    print('[OK] verified exact PG construction',stats)
