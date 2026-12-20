# A(52,14,8) = D(52,8,2) = 27

**The maximum is 27 groups of eight on 52 people when no pair can meet twice.** There are no restrictions on how often a person participates. In coding theory this is the maximum number of binary words of length 52 and weight 8 at minimum distance 14.

Christopher Nelson | Multitude Observatory - Multipass AI LLC | [ORCID 0009-0008-1359-2574](https://orcid.org/0009-0008-1359-2574) | support@multipassai.com

[Brouwer's table](https://aeb.win.tue.nl/codes/Andw.html#d14) gave 27 to 28 on 20 December 2026 UTC. It credits the lower bound to [Smith, Hughes and Perkins](https://doi.org/10.37236/1162). The [27 groups](packing27.json) use labels 0 through 51.

The [computer-assisted proof](PROOF.md) rules out 28. A count of appearances forces nearly all pairs of groups to meet. Deleting two carefully chosen groups leaves 26 groups meeting pairwise. Two exhaustive programs search the resulting grids. Among 22,433 candidates in the required case, every one lacks a possible group at one or both of the two required positions.

Multitude produced this work autonomously. Gemini developed the searches and GPT worked on the mathematical reduction and audits. A separate GPT session reviewed the proof, wrote [a further checker](independent52.py) from the incidence conditions and checked the computations. The searches share a mathematical reduction, bit sets and a compiler toolchain. This work has no formal proof in a proof assistant or independent human peer review. No priority claim is made.

## Quick checks

Run in the directory containing this README with Python 3.10 or later, standard library only, assertions enabled.

```bash
python3 check.py packing27.json 27
python3 verify_lemmas.py
python3 audit_extensions.py
python3 analyze_results.py results_all_1270.csv replay_all_1270.csv
python3 orbit_audit.py results_all_1270.csv replay_all_1270.csv
```

The first two commands check the construction, damaged inputs, relabeling, degree cases and anchor arguments. The third regenerates all 22,433 candidates from 1,579 productive prefixes and checks possible additions by enumerating cliques of unused pairs. The last two summarize both runs and match representatives with different identifiers.

A separate standard-library checker takes about half a minute on a desktop CPU.

```bash
python3 independent52.py
```

It checks the construction, rejects ten corruptions, counts the grid orbits by Burnside's lemma and reconstructs all candidates using exact covers. It uses `seeds.txt` and `prefixes.txt` and compares with `results_all_1270.csv`. It bounds misses by two, so its counts of single additions differ from those of `audit_extensions.py`. See [Section 6](PROOF.md#6-further-checks).

The prefix audit cannot detect a productive prefix missed by both the primary search and its log. Reproduce the full search to check completeness.

## Reproduce from scratch

These are substantial CPU searches. Use GNU C++17 with OpenMP on Linux x86-64, assertions enabled. The programs take a half-open range of representative IDs. Each writes into `out` in its working directory and **skips already recorded IDs**. Use fresh directories, never concurrent writers in one directory. The following commands are for a first run from the package root.

```bash
set -eu
mkdir -p trial-primary/out trial-replay/out
test ! -e trial-primary/out/results.csv
test ! -e trial-primary/out/cores.txt
test ! -e trial-replay/out/replay_results.csv
g++ -std=c++17 -O3 -march=native -fopenmp solver_fast/solve52_fast.cpp -o trial-primary/search
g++ -std=c++17 -O3 -march=native -fopenmp replay/replay52.cpp -o trial-replay/search
(cd trial-primary && ./search 0 1270)
(cd trial-replay && ./search 0 1270)
python3 audit_extensions.py --primary trial-primary/out/results.csv --logs trial-primary/out/cores.txt
python3 independent52.py trial-primary/out/results.csv trial-primary/out/cores.txt
python3 analyze_results.py trial-primary/out/results.csv trial-replay/out/replay_results.csv
python3 orbit_audit.py trial-primary/out/results.csv trial-replay/out/replay_results.csv
```

The orbit audit requires all 1,270 IDs in each file, rejects duplicates, reconstructs both numberings, and compares C totals and B counts in each orbit, the observed A multiplicities, and zero successes. Primary ID 147 equals replay ID 489. The replay combines the C22 and C31 totals, so its C counter alone cannot isolate the C22 subcase used by the proof. The initial pool sizes and separate C22 counts are checked by the prefix audit. Search times and output order depend on the machine.

Expected totals are 22,433 C22 and 10,900 C31 in the primary, 33,333 combined in the replay, 7,088 B in each, and zero 28-block results. Primary A10 counts four orders for each of the 72 expected A22 hits in the replay. There should be no A31 or A11 hits.

For a split run, retain each output separately. Run `python3 merge_replay.py merged.csv part1.csv part2.csv` for replay tables, then run the final orbit audit on the merged CSV. Use separate directories when resuming a failed attempt if its last line is incomplete. Verify coverage and do not count truncated records.
