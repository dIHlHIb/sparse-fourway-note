# Four reference values for sparse matrix partitioners

We gave KaHyPar 100 tries at splitting `Maragal_1` across four processors. Its best partition cost 30 units of communication. Under the same load limit, the minimum is 28. The two-unit gap is an example of what these four reference values let you measure.

Jenneskens and Bisseling named nine matrices their four-way strategy did not solve in their 2022 study. This package provides four assignments, the source for the searches that rule out lower costs, and the recorded results. [Short report (PDF)](paper/four-way-partitions.pdf) · [Report text](paper/note.md) · [2022 paper](https://webspace.science.uu.nl/~bisse101/Articles/jenneskens22.pdf) · [中文说明](README.zh-CN.md)

| Matrix | Nonzeros | Most entries per processor | Minimum communication volume | Complete lower-bound searches (implementation shipped) |
| --- | ---: | ---: | ---: | --- |
| ch4-4-b1 | 144 | 37 | 20 | Two independent searches (Codex included) |
| Maragal_1 | 234 | 60 | 28 | Two independent searches (Claude included) |
| Trefethen_20b | 147 | 38 | 31 | Primary implementation |
| ibm32 | 126 | 32 | 25 | Primary implementation |

Each row or column used by q processors adds q − 1 to the cost. Each processor may take at most floor(1.03 × ceil(nonzeros / 4)) entries. The package includes one lower-bound implementation per matrix. For the last two cases Claude independently confirmed the partition costs, checked some or all of the bisection masks, and checked part of the four-way search. Only Codex completed those two lower bounds. [Coverage by instance](RESULTS.md) The exclusions are computational; there is no proof-assistant formalization.

## Check an assignment

Python 3.10 or later can score the four witnesses offline. Each line of a witness gives a row, a column and a processor, all numbered from 1.

```sh
./reproduce
./reproduce --case Maragal_1 --score records/kahypar/Maragal_1.txt
```

The default checks coordinates, capacities, witness scores and the saved search records. For the original KaHyPar comparison, 100 seeds under one preset gave best costs of 21, 30 and 32 on the first three rows respectively. The raw scores and best partitions are included. These figures measure communication in the model; hardware runtime was not measured. [Raw runs](records/kahypar/scores.jsonl) · [Comparison settings](SOURCES.md#repeat-the-kahypar-comparison)

## Recompute a lower bound

The release was compiled with Apple Clang 21.0.0 on macOS. Rebuilding requires C11 and C++20 compilers on a Unix-like system. The full search can take hours. The default runs on one core. A single range checks only its own part of the search.

```sh
./reproduce --full --case Maragal_1
./reproduce --case ibm32 --range high/40
./reproduce --full
```

Use `--jobs N` for parallel ranges and `--work DIR` to select scratch space. The ibm32 and Trefethen_20b searches each have 24 low ranges and 96 high ranges. Their paired-bisection code supports at most 512 nonzeros, 64 rows and columns combined, and a capacity of at most 63 entries per processor. The ibm32 generator can use about 1.6 GB of temporary storage for sorted runs, in addition to its output table. `--work DIR` also places these files under DIR. [Search details](RESULTS.md) · [Original inputs and software](SOURCES.md)

Codex wrote the report and the bundled lower-bound searches for ch4-4-b1, Trefethen_20b and ibm32. Claude wrote the bundled Maragal_1 lower-bound search and the independent checks. The supplied ibm32 partition came from Claude’s local search. Priority for these four values is undetermined. If an earlier result used the same capacity and cost, a reference to its table, partition or lower bound would be welcome.
