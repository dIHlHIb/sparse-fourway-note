# Sources

The benchmark definition, balance rule and list of difficult instances follow Engelina Jenneskens and Rob H. Bisseling, “Exact k-way sparse matrix partitioning,” PDCO 2022. The authors report both ILP and GMP results and maintain public corrections. [Original paper](https://webspace.science.uu.nl/~bisse101/Articles/jenneskens22.pdf) · [Corrected results and data downloads](https://webspace.science.uu.nl/~bisse101/Mondriaan/Opt/)

The patterns originated in the SuiteSparse Matrix Collection. This experiment uses the coordinate numbering of the authors’ processed matrices, which matters when comparing partitions. The third column of their files describes an earlier partition. Only the coordinate pair is used as input to the four-way search. [SuiteSparse collection](https://sparse.tamu.edu/) · [Benchmark data](https://webspace.science.uu.nl/~bisse101/Mondriaan/Opt/)

| Instance | Upstream archive on the authors’ page | Member basename |
| --- | --- | --- |
| ch4-4-b1 | ILP matrices for three processors | ch4-4-b1.mtx-I3 |
| Maragal_1 | ILP matrices for three processors | Maragal_1.mtx-I3 |
| Trefethen_20b | MP bipartitioned matrices | Trefethen_20b.mtx-I2f |
| ibm32 | MP bipartitioned matrices | ibm32.mtx-I2f |

The release includes our four-way assignments. The original archives, authors’ solver code and third-party binaries are available from their respective distributors. To check the original inputs, put the four listed files into one directory and run `./reproduce --upstream DIR`. The verifier checks both the original byte digest and every coordinate. Each canonical coordinate digest in `instances.json` hashes numerically sorted, one-based pairs written as two decimal integers separated by one space, followed by a newline.

The ibm32 witness came from Claude’s local search. Codex developed the support and paired-bisection searches. The Maragal replay uses Claude’s independent C implementation. The original code in this repository uses GPL-3.0-only. The license concerns this project's code and documentation; the source collections retain their own terms. KaHyPar is an optional, separately installed dependency for the comparison script. [License](LICENSE) · [KaHyPar](https://github.com/kahypar/kahypar)

## Repeat the KaHyPar comparison

The optional baseline uses KaHyPar 1.3.7 with its direct connectivity preset, four equal maximum block weights, epsilon 0.03 and seeds 0–99. Vertices are matrix entries in numerical row-major order. Hyperedges are nonempty rows followed by nonempty columns. Processor labels in the reference witnesses are discarded before partitioning. The Python script scores the output assignments independently.

Install the `kahypar==1.3.7` Python package in an environment that supports it. Download the corresponding preset, then choose a new result directory.

```sh
curl -fL https://raw.githubusercontent.com/kahypar/kahypar/v1.3.7/config/km1_kKaHyPar_sea20.ini -o km1.ini
python3 baseline.py --config km1.ini --output my-kahypar-results
./reproduce --case Maragal_1 --score my-kahypar-results/Maragal_1.txt
```

The script checks the preset digest before running. The quick check and the exact lower-bound programs have no KaHyPar dependency. [KaHyPar source](https://github.com/kahypar/kahypar) · [Tagged preset](https://github.com/kahypar/kahypar/blob/v1.3.7/config/km1_kKaHyPar_sea20.ini)
