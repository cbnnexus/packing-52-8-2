# A(52,14,8) = D(52,8,2) = 27

**Theorem.** The maximum number of eight-element subsets of a 52-element set in which no pair occurs twice is 27. This is also the maximum size of a length-52 binary constant-weight code of weight 8 and minimum distance at least 14, since the distance between two incidence vectors is 16 minus twice the intersection size.

This is a computer-assisted proof. [Brouwer's table](https://aeb.win.tue.nl/codes/Andw.html#d14) listed 27–28 on 20 December 2026 UTC and credited the lower bound to [Smith, Hughes and Perkins](https://doi.org/10.37236/1162). We give a construction for completeness. For related work, [Wenguo Tian](https://zenodo.org/records/25178980) studies length 53 using replication counts and disjointness. The arguments below are for length 52 and do not require the result at length 53. The upper bound uses a special block meeting all the others. Deleting two carefully chosen blocks then leaves a single pattern to enumerate. All symmetries used below are relabelings. No automorphisms, rounds, regularity or full participation are assumed.

## 1. Construction

In $\mathrm{PG}(2,7)$ delete the five points $[1:t:t^2]$ for $0\le t\le4$. No three are collinear by the Vandermonde determinant over $\mathbb F_7$. Of the 57 lines, each of size 8, exactly

$$57-5\cdot8+\binom52=27$$

avoid the deleted points. Any two of these lines meet once. The explicit blocks in `packing27.json` use labels 0 through 51. The checker `check.py` finds 756 covered and 570 uncovered point pairs, 351 block intersections of size one, and point degrees $3^7\,4^{30}\,5^{15}$.

## 2. Counting

Write $r_i$ for the number of blocks through point $i$, allowing zero. If 29 or more blocks exist, retain any 29 and recompute degrees. They sum to 232. Moving a unit from a larger to a smaller degree when the difference is at least two decreases the sum of binomial coefficients. Hence

$$\binom{29}2\ \ge\ \sum_i\binom{r_i}2\ \ge\ 24\binom52+28\binom42=408>406,$$

a contradiction. The first inequality holds because each pair of blocks meets at most once.

Suppose now there are **28 blocks**. Form a simple graph on them, joining disjoint blocks. Write $e$ for its number of edges and $d_B$ for the graph degree of block $B$. We have $\sum_i r_i=224$ and $\sum_i\binom{r_i}2=378-e$, so

$$e+\sum_i (r_i-4)(r_i-5)/2=378-4\cdot224+10\cdot52=2.$$

All summands are nonnegative integers. Only $3,4,5,6$ are possible degrees. With $n_j$ the number of points of degree $j$, we have $e+n_3+n_6=2$ and $n_5=16+n_3-2n_6$. This leaves the following possibilities.

| $n_3$ | $n_4$ | $n_5$ | $n_6$ | $e$ |
|---:|---:|---:|---:|---:|
|0|36|16|0|2|
|0|37|14|1|1|
|0|38|12|2|0|
|1|34|17|0|1|
|1|35|15|1|0|
|2|32|18|0|0|

Let $c_j(B)$ count degree-$j$ points in $B$. Counting the blocks that meet $B$ gives $\sum_{i\in B}(r_i-1)=27-d_B$, or

$$2c_6(B)+c_5(B)-c_3(B)=3-d_B. \tag{1}$$

## 3. Excluding degree six

Suppose $x$ has degree six. Its six blocks cover $1+6\cdot7=43$ points. Call their union $U$ and the nine remaining points $O$. Each of the other 22 blocks contains two points of $O$ plus one for each of the six blocks it misses, since the six sets left on removing $x$ are disjoint. Thus the degree sum on $O$ is $44+D$, where $D$ counts disjoint pairs crossing from the six blocks to the other 22.

If $D>0$, the table forces $e=D=n_6=1$ and $n_3=0$. All nine points in $O$ must have degree five since their sum is 45. The outside block missing one of the six contains three such points, contradicting (1), which gives $c_5=2$ there.

Hence $D=0$ and every outside block uses exactly two points in $O$. If $n_6=1$, the nine degrees in $O$ are at most five with sum 44, hence eight fives and one four. If $n_6=2$, then $n_3=e=0$ and the other degree-six point lies in $O$ by (1). The remaining eight degrees sum to 38 and are six fives and two fours.

In either case take a degree-four point $f$ in $O$. Let $t$ be the number of its four blocks containing the other degree-six point, zero if none exists. Thus $t\le1$. Put $h=\sum_{B\ni f} d_B\le e$ since two blocks through $f$ cannot be disjoint. By (1),

$$12-h-2t\ \le\ \sum_{B\ni f}c_5(B)\ \le\ |U\cap\{i:r_i=5\}|+4-t.$$

Indeed, each degree-five point of $U$ occurs with $f$ at most once, and the second point from $O$ can have degree five in at most $4-t$ blocks. The number of fives in $U$ is $6+n_3$ in both cases by the table and the counts in $O$. This forces $h+t+n_3\ge2$, impossible because $h+t+n_3\le e+(n_6-1)+n_3=1$.

## 4. A single 26-block pattern suffices

Call a block normal if $d_B=0$, and call the other blocks endpoints. We seek a normal anchor $B$ containing no degree-three point. By (1) its points have degrees $5,5,5,4,4,4,4,4$. The other 27 blocks fall into classes by their unique point on $B$, of sizes $4,4,4,3,3,3,3,3$. Call the classes of size four large.

For any candidate anchor count the endpoints in its large classes. Summed over all candidates this count is at most $4\sum_E c_5(E)$ over endpoints $E$, because each degree-five point in $E$ belongs to only four other blocks. The following bounds use (1). In the one-edge case at most one endpoint can contain the unique degree-three point, so $\sum_E c_5(E)\le2+2+1$.

| Disjointness edges | Candidates at least | Total endpoints in large classes at most | Achievable count at one anchor at most |
|---|---:|---:|---:|
| none | $28-6=22$ | 0 | 0 |
| one | $26-3=23$ | 20 | 0 |
| two sharing a vertex | 25 | $4(2+1+2)=20$ | 0 |
| two vertex-disjoint | 24 | $4(2+2+2+2)=32$ | 1 |

The last column follows by averaging. Choose such an anchor. Two large classes $H,V$ consist entirely of normal blocks. Write $C$ for the third large class.

**Delete two blocks in distinct size-three classes, covering every disjointness edge.** With no edges choose any two such classes. With one edge delete one endpoint, and with two incident edges delete their common endpoint. In either situation also delete an arbitrary block from a different size-three class. With two vertex-disjoint edges, at most one of the four endpoints is in a large class. Choose an endpoint in a size-three class on the edge with the fewest such choices. The other edge has both endpoints in size-three classes, distinct because disjoint blocks cannot have the same anchor point. Choose one in a different class from the first deletion.

The remaining 26 blocks all meet pairwise exactly once. Their classes on $B$ have sizes

$$(4,4,4,3,3,3,2,2).$$

Each missing block must restore a different size-two class. Both must meet every block of $H,V$, which were normal in the **original** packing. This argument covers every case of Section 2 left after Section 3.

### Grid and relabeling

Remove the anchor point from each non-anchor block, calling the resulting seven-set a row. Within a class rows are disjoint. Between different classes of the 26-block family they meet exactly once. The four rows of $H$ and four of $V$ define 16 distinct grid points by their intersections, three private points per row and four points in neither class, totaling 44. A row meeting all eight rows once is called full. All 19 rows outside $H,V$ in the original family are full.

A full row uses a nonempty matching of $k$ grid cells in distinct rows and columns, one private point for each unmatched row and column, and $k-1$ of the four remaining points. Thus there are

$$\sum_{k=1}^4\binom4k^2 k!\,3^{8-2k}\binom4{k-1}=40\,272$$

full rows with 208 possible matchings. Four rows in $C$ give an unordered set of four cell-disjoint matchings. Every grid row and column must occur at least once, as each has only three private points. The total number of matched cells is at most eight since the demand for points outside both classes is that total minus four.

Conversely these conditions suffice. Assign distinct private points to the rows needing them in each pool of three and assign disjoint subsets of the required sizes from the pool of four. Any two such assignments are equivalent by independent permutations within those pools, extending bijections arbitrarily on unused elements. The remaining relabelings on the grid permute its rows and columns and optionally transpose it, giving $24^2\cdot2=1\,152$ actions. No other symmetry is needed.

There are 1,276,986 admissible unordered matching sets and **1,270 orbits**. The replay enumerates increasing quadruples of matching indices and retains lexicographic minima among the 1,152 images after sorting each image. The primary program can first put a largest matching on the diagonal by row and column permutations, then try the others in nonincreasing size order and take orbit minima. The sum of the sizes of the distinct orbits is 1,276,986. The Python audit independently grows matching sets one member at a time from the empty set. At each depth it extends each representative by every legal next matching, merging equivalent children. Deletion of any member gives a parent covered at the preceding depth, so this generates every orbit. The bound on occupied cells at depth $j$ is $4+j$ since each future matching needs at least one cell.

## 5. Exhaustive computation

For a fixed representative of $C$, form the pool of all full rows meeting each of its four rows once. The only search needed after Section 4 is called `C22` in the programs. The following pseudocode specifies it completely.

```text
choose(pool, sizes, prefix):
    if sizes is empty:
        test the two restorations of prefix
        return
    for each subset T of pool of size sizes[0] with its rows mutually disjoint:
        if the preceding class has this same size, respect the class order
        Q = {u in pool : u meets each member of T exactly once}
        choose(Q, sizes[1:], prefix followed by T)

choose(initial pool, [3,3,3,2,2], empty)
```

At each step the pool is precisely the rows compatible with all previously chosen classes. Distinct classes of the same size have distinct minimum and maximum row indices, so they can be sorted without loss. Only the **order of classes** is imposed, never that all indices in one class precede all indices in another. The primary orders the triples by decreasing maximum, the replay by increasing minimum. Both order the pairs by increasing minimum. Within a class, disjoint neighbors are intersected to generate its subsets. The row indices used within a smaller pool preserve the global order. A partial choice can be abandoned if its common neighbors meeting it once are fewer than the rows still required in other classes. When ordering three triples by their maxima, the largest maximum must have the six members of the other two triples below it and the second at least five (including its own other two members). The symmetric minimum test holds in reverse order. The first loops use the weaker bound of six indices before (or after) the extremum even before restricting to rows meeting the first triple. These are necessary conditions only.

After selecting the first triple, the primary also iteratively removes rows having fewer than seven neighbors meeting them once in the remaining pool. Each of the ten required rows meets all rows outside its own class, at least seven. Inductively no member of a solution is removed. The replay omits this pruning. Both check pool capacities with assertions enabled. The global bit vectors use at most 32 words of 64 bits each. The local vectors use four such words. An overflow of either capacity stops the search.

For each size-two class try **all** 40,272 full rows, even rows outside the initial pool. Reject rows hitting their own class or meeting any row of any other class more than once. Try every pair of survivors, one from each list, whose mutual intersection has size at most one. Adding back the two different anchor points then gives a packing. Disjointness across classes is allowed in this step. Conversely the two deleted blocks must pass these tests.

### Primary output and extension audit

The primary search covered all 1,270 representatives in `results_all_1270.csv`. Its largest initial pool had 1,468 rows. In the branch containing C22 the largest local pool after a first triple had 145 rows. **22,433** choices reached the C22 restoration test, in **120** representatives. None extended. These counts refer to labeled choices after fixing the representative, not isomorphism classes of complete packings.

As a separate check, `audit_extensions.py` read the logged classes, identified the matching representative, reconstructed each 26-block family on all 52 labels, checked sizes and all block intersections, and compared the number of distinct choices per representative with `hits13_22`. It then joined two points if no block covered that pair. A new block through a given anchor point is exactly that point plus a seven-clique in its neighborhood in this graph. This allows even additions missing some of $H,V$. The recursion tries each possible least vertex, restricting later vertices to larger neighbors, and stops if too few remain. It also recovers a known pair of removed rows as a positive control.

| Numbers of possible additions through the two required points, sorted | Choices |
|---|---:|
| 0, 0 | 1,082 |
| 0, 1 | 615 |
| 0, 2 | 20,736 |

Thus even before comparing two additions, at least one required point has no possible addition in every case. The search therefore excludes 28. Together with Sections 1 and 2 this proves the asserted maximum, subject to correctness of the finite computations.

### Reproducibility and replay status

The portable file `prefixes.txt` stores the 1,579 distinct productive prefixes of the primary C22 search. Each line gives the decimal representative index and nine hexadecimal 44-bit masks in groups of three, one group per triple. Bits 0–15 are grid cells in row-major order, 16–27 horizontal and 28–39 vertical private points grouped by threes, and 40–43 the remaining points. The audit rebuilds $C$, checks all 1,270 initial pool sizes, and enumerates every pair of disjoint-row pairs meeting across pairs in one point per row combination. It reproduced exactly the same set of 22,433 cores as the raw logs. This compact file checks the final stages quickly. It does not certify that the prefix list is exhaustive.

An earlier primary version allowed the core log to be flushed under a different lock from the writer's. We corrected this and reran the entire primary enumeration with the supplied `solver_fast/solve52_fast.cpp` (SHA-256 `a153507b86b4fb0c9d321699229f30185be620580166c15541fc87ddfc55e5fe`). The table here uses this rerun. Three batches supplied 580, 620 and 112 finished rows. All 42 overlapping rows agreed on all integer statistics. Each of the 1,270 distinct rows also matched the earlier run on all 13 integer statistics. We compared the entire set of C22 cores from the fresh logs with both reconstructions. The replay uses a separate implementation without this log.

Both search families also enumerate extra patterns from a broader reduction. Those are unnecessary for this proof. The primary found 288 ordered A10 hits, zero A11, 22,433 C22, 10,900 C31, 7,088 B and zero 28-block packings. Both programs found 160 C and 32 B hits on a construction-derived control.

`replay/replay52.cpp` (SHA-256 `26567a9a301406e5fc89e105c2a6cee93f93c69d6bae5003db08f93aa0c9a89c`) is a second implementation sharing the mathematical reduction and bit-set approach. It uses a different row generator, brute-force matching enumeration, opposite triple order, no iterative degree pruning and a recursive final class search. It combines C22 and C31 into one counter. `orbit_audit.py` maps the two different representative numberings before comparing that sum and the B counts. In A10 the primary counts the two pairs of equal sizes in $(3,3,2,2)$ in four orders, or the three triples in $(3,3,3,1)$ in six orders, whereas the replay counts each once. This comparison tests consistency with these multiplicities. Both programs must report zero full packings.

The full 1,270-representative replay is complete in `replay_all_1270.csv` (zero missing, duplicate, or out-of-range IDs and zero 28-block packings). `orbit_audit.py` and `analyze_results.py` confirm exact per-orbit agreement across all 1,270 mapped representatives (including primary 147 = replay 489, which accounts for 31,104 combined C hits and 6,912 B hits), with reconciled totals of 72 A22 hits in 6 orbits (matching 288 ordered primary A10 hits and 0 A11/A31 hits), 33,333 combined C hits in 126 orbits (matching 22,433 C22 plus 10,900 C31), and 7,088 B hits in 7 orbits. The C22 counts are separate in the primary output only. The CSVs are audit summaries. Verification of search completeness requires running the enumeration or auditing its implementation. This is not a formal proof in a proof assistant.

## 6. Further checks

The Python program `independent52.py` reads the construction as an incidence matrix, counting point pairs with columns and computing distances and intersections with rows. It also checks the degree arithmetic and two parts of the exclusion by different methods.

### Counting grid orbits by fixed sets

For each of the 1,152 grid actions, partition the 208 matchings into cycles. An invariant set of matchings is a union of whole cycles. Start with one way to occupy no cells using zero matchings. For each cycle, either omit it or add it. Addition requires that all the cells in the cycle be distinct and unoccupied. Keep counts indexed by the number of matchings and the set of occupied cells. Discard states with more than four matchings or with more than $4+j$ cells for $j$ matchings. At the end count only states with four matchings and all eight grid axes represented.

The identity fixes 1,276,986 admissible sets. Across the group the sum of fixed-set counts is 1,463,040. By Burnside's lemma this gives $1\,463\,040/1\,152=1\,270$ orbits without choosing canonical representatives.

### Exact covers on the old blocks

For each of the 120 representatives with C22 hits, `seeds.txt` lists the representative number followed by the four masks of $C$ in the format of Section 5. Each prefix fixes 21 rows, namely the 12 rows from $H,V,C$ and the nine from the three triples. For each of the 44 points outside the anchor form its list of incident rows. Seven points fit as the next row exactly when their lists partition the 21 rows, allowing empty lists. Choose a point on the first uncovered row, remove all rows it covers and continue, rejecting overlaps. After covering all rows, fill any remaining places with points whose lists were empty. From these seven-sets take two pairs of rows, disjoint within each pair, with all four cross-intersections of size one. This regenerates the 22,433 choices in Section 5.

To test a new block through either required anchor point, use incidence lists on all 26 blocks. Every point occurs in each candidate family, as checked directly. Mark the blocks through the required point covered. For each first unmarked block, branch on covering it with one point or marking it missed. A chosen point must have no marked block on its list. Stop after choosing seven further points and count any still unmarked blocks as missed. By Section 2 a block in a 28-block packing can miss at most two others, so discard branches with more than two misses.

This gives 1,082 cases with no addition at either point and 21,351 with exactly one addition at one point and none at the other. The difference from the earlier counts comes from bounding the number of misses. Both methods leave at least one required class impossible to restore in every case. Neither reconstruction from productive prefixes alone rules out omitted prefixes. That part of the argument uses the full searches.
