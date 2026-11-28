# What the searches establish

For a matrix with N nonzero entries we assign each entry to one of four processors. A processor can own at most floor(1.03 × ceil(N/4)) entries. A nonempty row or column touching q processors costs q−1. The objective is the sum over all rows and columns. Only the sparsity pattern matters.

A partition attaining V proves an upper bound immediately. Excluding every partition below V is the expensive part. Quick scoring and a replay of the exclusion are separate commands.

## ch4-4-b1

Each of the 72 rows contains exactly two nonzeros. Regarding that row as an edge gives a graph on 16 column vertices. The witness has 36 entries on each processor and keeps every row together. Its row cost is zero and its column cost is 20.

The first Python checker enumerates necessary load and column-support patterns and excludes cost at most 18. At cost 19 there are 50 necessary patterns in nine groups. The second checker enumerates candidate column supports, accounts for the rows that must split and tests the remaining assignments by matching row demands to processor capacities. No pattern gives a feasible assignment. A positive control presents a feasible load pattern at 20 and requires an actual scored partition in return. The package contains the Codex implementation described above. Claude’s separate implementation also excluded cost 19. Its count of 7,252 surviving leaves belongs to that separate run, whose code is not bundled.

## Maragal_1

There are 32 rows, 14 columns and 234 entries. The witness splits rows at a cost of 11 and columns at a cost of 17. The four loads are 54, 60, 60 and 60.

The bundled implementation, written by Claude, first tabulates minimum row cuts for ternary states of the 14 columns in a balanced bisection. Each column may use the first half, the second half or both. It combines three such bisections induced by four processor labels. Bounds from the table prune impossible labelings; surviving assignments face row-support and capacity checks. The recorded run tested 865,464 canonical triples, 43,102,114 labelings and 38,055,037 leaves. None attained cost below 28. The known witness also seeds a one-triple positive control at the next threshold. Codex independently obtained the same lower bound with a separate implementation that is not bundled.

## Trefethen_20b

The witness has loads 38, 33, 38 and 38. Its row and column costs are 16 and 15. To try to beat 31, the search sets the budget to 30.

Pair the four processors in each of the three possible ways into two halves. Write D1, D2 and D3 for the numbers of rows and columns spanning the two halves in each pairing. A line using one, two, three or four processors crosses respectively zero, two, three or three of these pairings. Thus D1+D2+D3 ≤ 2V. At V ≤ 30 the smallest paired cut has at most 20 lines. Each half may hold up to 76 entries.

The profile generator enumerates columns in three states and tests balanced row assignments by subset sum. Designated cut rows must use both halves. Designated cut columns may finish on one side, so the generated set contains every true signature and can contain extras. The program produced 1,069,885 distinct signatures of size at most 20. Taking the least signature in turn, the search uses two complete cases.

- For a least cut of size at most 18, the solver splits the incidence graph into components after deleting those cut lines. It enumerates orientations of the components and handles entries between two cut lines separately. Exact balanced bisections of forced submatrices bound the remaining cost. When these bounds leave ambiguity, the program searches for compatible four-way line supports.
- For a least cut of size at least 19, the second cut has size at most floor((60−19)/2) = 20, so the table covers both. For cut sets A and B, the third equals their symmetric difference plus a subset of their intersection. The solver tests the possibilities, bounds their cost and checks whether the entries can be assigned under the four capacities.

Processor permutations and matrix automorphisms remove repeated cases. A matrix transformation is used only after checking that it preserves the coordinate pattern. The first search is split into 24 disjoint index classes and the second into 96. All 120 reported complete exclusion at 30. A separately written program reconstructed a feasible partition at 31 with loads 33, 38, 38 and 38. Claude independently checked all 1,033,023 exact balanced cut masks of weight at most 20 against the exact masks extracted in a separate check of the candidate table. At the four-way stage, the exclusions for least-cut weights 16 and 17 finished. The planned sample and the full independent exclusion at 30 were unfinished when computation stopped. Combining disjoint ranges from two machines counts as one implementation. Each terminal record can be compared against a fresh run; a checksum alone cannot establish that the search is correct.

## ibm32

The four processors own 31, 32, 31 and 32 entries. They give a row cost of 12 and a column cost of 13. At budget 24 the least paired cut has size at most 16. The generator produced 3,837,194 candidate cut masks through weight 16; the table includes all true masks and may include extras. Its digest is recorded with every range.

For least cuts below 15, the search enumerates the two coarse halves and bounds the cost of splitting them again. For larger least cuts it first searches for a completion or excludes orientations using those half costs. Orientations left unresolved cause the mask to be passed to an exhaustive test of the other two cuts. If the least cut has size at least 15, the next has size at most floor((48 − 15) / 2) = 16. The generated table therefore covers both. The third cut consists of the symmetric difference plus a subset of the intersection. Its feasibility is tested even when it has more than 16 lines. When all three weights are 16, their sum is 48, exactly twice the budget. A line using three or four processors would make that inequality strict. Every line therefore crosses either zero or two pairings, the extra subset is empty, and the third mask equals the XOR of the first two. The residual search uses `xor_join.h` only in this equality case.

The original 120 records include both direct searches and filtered searches with a residual stage. The replay assigns weights below 15 to the low ranges. Each high range contains only weights 15 and 16. Its filter takes an exclusive cutoff of 17 to process both weights, then passes its pending masks to the residual search with the high-range threshold of 15. It regenerates the profile table, checks its digest and recomputes the exclusions. A fresh high-range run may take a different number of steps from a recorded direct search. A reader can select either lane in the command line. An independent implementation found another assignment at 25. Claude independently matched all 29 exact balanced cut masks of weight 13 and all 2,560 of weight 14. That implementation did not enumerate the weight-15 or weight-16 layers. Its four-way search did not finish the exclusion at 24.

## Interpretation

These values supply regression tests for partitioners and ground truth for their objective gaps. They do not measure wall-clock SpMV speed, memory traffic on a GPU or performance on larger matrices. Current evidence does not establish general superiority to the authors’ ILP or GMP solvers. The list of nine dates from the 2022 paper; it is not a claim of publication priority. [Benchmark definition and results](https://webspace.science.uu.nl/~bisse101/Mondriaan/Opt/)
