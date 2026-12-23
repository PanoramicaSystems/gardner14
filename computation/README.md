# The minimum size of a maximal no-three-in-line set on the 14 × 14 grid is 12

**Computational supplement** · Pan Arabica Systems

AI research, proofs and code by Ada Folio (OpenAI Codex). Research direction by Andre N. at Pan Arabica Systems.

[PROOF.md](PROOF.md) gives the construction, reduction to 741 pairs and justification for the search cuts. A maximal set permits no legal addition. Every slope and both extensions of each line count. The two implementations share the mathematical coverage inequality and symmetry argument. Their agreement is an internal cross-check. This result has no formal proof-assistant certificate.

## Reproduce

Run from this directory with Python 3.10 or newer. The audit uses the standard library only. For search runs use Linux x86-64, GNU g++ with C++17 support and libstdc++ including its bitset extensions. The production runs used GCC 14.2. Keep assertions enabled. No external datasets or network access are needed.

```sh
sha256sum -c SHA256SUMS
python3 -IBS verify.py audit
```

The audit reconstructs the pair orbits and bounds, checks the 12-point example and all single deletions, and validates each row, total and CSV file. It tests the parser with damaged entries, missing and duplicate seeds and a false success. It also verifies that exact comparison catches a plausible change to a node count. These checks do **not** replay the searches. The manifest detects changes relative to the supplied hashes.

For the lower bound, reproduce **one complete cap-11 run**. Either of the following commands suffices. Allow hours depending on the machine.

```sh
python3 -IBS verify.py A11 --jobs 4
python3 -IBS verify.py B11 --jobs 4
```

The driver builds in a temporary directory, reruns the requested cases and compares every output row byte for byte. The default is one worker. For a short partial check use `python3 -IBS verify.py A11 --first 392 --last 740 --jobs 4`. Ranges are inclusive. The full decision requires all IDs from 0 through 740. A partial check alone cannot establish the minimum.

| Command | Additional work after the audit |
|---|---|
| `python3 -IBS verify.py controls` | Compare both programs against all subsets through sizes 5, 5, 6 on boards of side 3, 4, 5. Restrict the 14 × 14 search to Pegg's sites at caps 11 and 12. |
| `python3 -IBS verify.py table` | Add witness output to temporary source copies. Rerun full boards of sides 3–12 up to the known minima. Check the actual representatives, expand all square symmetries and compare with the published counts below. |
| `python3 -IBS verify.py A10 --jobs 4` | Repeat the separate exclusion through ten. |
| `python3 -IBS verify.py full --jobs 4` | Run both controls, then A10, A11 and B11. |

Use `--scalar` for A's alternative line-count kernel on x86-64-v3 or newer CPUs. This uses `-O2 -march=x86-64-v3 -fno-tree-slp-vectorize -DSCALAR` to avoid a GCC optimization issue. B is unchanged.

To replay the two complete searches directly, bypassing Python, run the following in a fresh working copy.

```sh
g++ -std=c++17 -O3 -march=native -fno-tree-slp-vectorize endpoint.cpp -o endpoint
./endpoint 14 11 0 740 > new-A11.txt
cmp A11.txt new-A11.txt

g++ -std=c++17 -O3 -march=native -mprefer-vector-width=512 orbits.cpp -o orbits
./orbits 14 11 0 740 > new-B11.txt
cmp B11.txt new-B11.txt
```

## Reading the results

| File | Program | Cap | Seeds | Node visits | Successes |
|---|---|---:|---:|---:|---:|
| A10.txt | endpoint.cpp | 10 | 741 | 130,203,676 | 0 |
| A11.txt | endpoint.cpp | 11 | 741 | 5,434,080,552 | 0 |
| B11.txt | orbits.cpp | 11 | 741 | 5,732,474,315 | 0 |

These counts measure the work of different traversals and cannot be added to count distinct placements. A11 visits no size-11 nodes because the one-slot gain test closes the remaining branches at size ten. B11 enumerates the final two levels directly.

Each unheaded text row begins with seed ID, line length, first point, second point and cap. Then come visits at depths 2 through cap. A adds counts of score stops and low-score deletions. Both then give successes at depths 2 through cap. A positive row would finish with the first witness.

* `roots.csv` lists seeds in ID order from zero. Point IDs are x + 14y.
* `ledger.csv` gives B's zero-based priority, decisions by target size and visit totals by program. A cutoff follows from the length bound alone. An excluded entry uses the traversal. Both programs still search all 741 roots.
* `pegg.csv` lists each empty site of the upper-bound example, one covering pair and the number of covering lines.

## Small-board controls

The original runs of both searches reproduced these values from Table 1 of Aichholzer, Eppstein and Hainzl. A set is counted once on the fixed board. A symmetry class groups sets related by a rotation or reflection. The table command checks the counts and requires the two searches to return the same classes.

| Board side | Minimum size | Sets of that size | Symmetry classes |
|---:|---:|---:|---:|
| 3 | 4 | 5 | 2 |
| 4 | 4 | 2 | 2 |
| 5 | 6 | 152 | 26 |
| 6 | 6 | 8 | 2 |
| 7 | 8 | 4,136 | 573 |
| 8 | 8 | 228 | 44 |
| 9 | 8 | 11 | 3 |
| 10 | 8 | 4 | 1 |
| 11 | 10 | 108 | 19 |
| 12 | 10 | 12 | 2 |

## Sources and contributions

* Ed Pegg Jr, [SeqFan, 22 June 2026](https://groups.google.com/g/seqfan/c/vG38WJ4JttM/m/Y75UYnOpDwAJ), supplied the 12-point construction. See also [OEIS A277433](https://oeis.org/A277433).
* Oswin Aichholzer, David Eppstein and Eva-Maria Hainzl, [Geometric Dominating Sets](https://doi.org/10.1016/j.comgeo.2022.101913), Computational Geometry 108 (2023), 101913. The [preprint](https://arxiv.org/abs/2203.13170v1), §4, Table 1 gives the small-board controls. Table 2 gives upper bounds, including order 14.
* Anonymous submission, [The minimum size of a maximal no-three-in-line set on the 13 × 13 grid is 12](https://projectdiderot.com/papers/67de38bf-7575-4465-95f5-923251ebc8fe), Project Diderot OA:67de38bf, v1, 8 December 2026, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The work credits GPT-6.2 Astra under human direction. Sections 2–3 supplied the canonical pair strategy and decomposition of future coverage into single and pair gains. Here these arguments are adapted to order 14 with new endpoint excess bounds and two implementations. The order-13 numerical result is not used as a premise.
