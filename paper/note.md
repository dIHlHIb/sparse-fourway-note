# Four reference values for balanced sparse matrix partitioning
Computational note · 28 November 2026

Jenneskens and Bisseling [1] listed nine small sparse matrices on which their four-way partitioning strategy did not obtain an optimum. We give feasible partitions and exhaustive lower-bound computations for four of them. The resulting values can be used to score heuristic partitioners under an exact load limit. They concern communication volume in the model of [1].

## Problem and results
Each nonzero is assigned to one of four processors. Each processor may own at most floor(1.03 × ceil(N/4)) entries, where N is the number of nonzeros. A nonempty row or column shared by q processors contributes q − 1. Summing these contributions gives the communication volume V. A witness can be scored by scanning its entries once.

| Matrix | Nonzeros | Capacity | Row cost | Column cost | Minimum V |
| --- | ---: | ---: | ---: | ---: | ---: |
| ch4-4-b1 | 144 | 37 | 0 | 20 | 20 |
| Maragal_1 | 234 | 60 | 11 | 17 | 28 |
| Trefethen_20b | 147 | 38 | 16 | 15 | 31 |
| ibm32 | 126 | 32 | 12 | 13 | 25 |

Row and column costs describe the supplied witnesses. For ibm32, for example, the four loads are 31, 32, 31 and 32. Its score of 25 is an upper bound. The separate computation excluding every assignment of cost 24 or less supplies the lower bound.

## What these values measure
Using KaHyPar 1.3.7 with its direct connectivity preset [3], we ran seeds 0 through 99 on each of the first three matrices in the table. The best scores were 21, 30 and 32 in table order. Thus the best Maragal_1 assignment in this experiment costs two more than the minimum, and the other two cost one more. The package includes all 300 scores, the best assignments and the comparison settings. The experiment did not measure parallel matrix-vector multiplication time.

The authors' benchmark [2] provides the processed matrix coordinates and reference results for other instances. We have not established publication priority for these four values. The reported contribution is a set of checkable benchmark answers.

<!-- page -->

## How the lower bounds were obtained
In ch4-4-b1 each row has two entries. The search enumerates column supports and possible processor loads. After excluding costs through 18, it checks all 50 admissible profiles at cost 19. For Maragal_1, the checker tabulates balanced bisections of the 14 columns and tests compatible assignments under the four capacities. It exhausts 865,464 canonical triples below the target value of 28.

For the two remaining matrices, group the four processors into pairs in each of the three possible ways. For pairing i, let D_i count rows and columns that touch both halves. A line using one, two, three or four processors crosses zero, two, three or three of the pairings, respectively. Its contribution to their sum is therefore at most twice its contribution to V. Summing over lines gives D_1 + D_2 + D_3 ≤ 2V.

A putative Trefethen_20b partition at cost 30 must therefore have a pairing with at most 20 crossing lines. For ibm32 at cost 24 the bound is 16. We enumerate a superset of possible crossing-line sets up to those limits, obtaining 1,069,885 and 3,837,194 candidates. Conditional on the smallest cut, the search either bounds the remaining half costs or tests the other cuts and the capacity constraints directly. Details of the split, symmetry checks and range coverage appear in RESULTS.md. All 120 primary ranges finished for each matrix.

## What was checked
For ch4-4-b1 and Maragal_1, two independent searches reached the same lower bound. One implementation per case is included. For Trefethen_20b, Claude verified the feasible cost of 31 and independently matched all exact balanced cut masks through weight 20. For ibm32, Claude verified 25 and matched the weight-13 and weight-14 layers. Only Codex completed the four-way exclusions for these last two cases. All four optimality claims rely on executable search code. There is no proof-assistant formalization.

Run ./reproduce to score the four assignments and check the saved records. Run ./reproduce --full --case ibm32 to regenerate the candidates and replay the entire ibm32 exclusion. The coordinate digests in instances.json tie each witness to the processed benchmark. Codex wrote this note and the bundled ch4-4-b1, Trefethen_20b and ibm32 searches. Claude wrote the bundled Maragal_1 search and the independent checks. The ibm32 witness came from Claude’s local search.

## References
[1] E. L. Jenneskens and R. H. Bisseling. Exact k-way Sparse Matrix Partitioning. IEEE IPDPS Workshops, 2022, pp. 754–763. [Paper](https://webspace.science.uu.nl/~bisse101/Articles/jenneskens22.pdf)
[2] R. H. Bisseling et al. Optimal sparse matrix partitioning. Benchmark files and errata. [Database](https://webspace.science.uu.nl/~bisse101/Mondriaan/Opt/)
[3] KaHyPar, version 1.3.7. Direct connectivity preset, km1_kKaHyPar_sea20.ini. [Preset](https://github.com/kahypar/kahypar/blob/v1.3.7/config/km1_kKaHyPar_sea20.ini)
