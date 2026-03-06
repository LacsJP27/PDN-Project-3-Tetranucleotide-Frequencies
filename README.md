# PDN Project 3 — Tetranucleotide Frequencies (OpenMP, C)

School project exploring **parallel DNA sequence analysis** using **OpenMP** in C. The programs parse a FASTA-like `.fna` file, compute **tetranucleotide frequencies** (all length-4 substrings over `A,C,G,T`, i.e., **256 bins**), and write both results and timing output to CSV.

This repo is organized into two parts:

- **Problem_2:** compute the **average** tetranucleotide frequency across all genes (multiple parallelization/synchronization strategies).
- **Problem_3:** compute the **median** tetranucleotide frequency across all genes (baseline vs. map-reduce style parallelism).

---

## What are “tetranucleotide frequencies”?

For each gene sequence of length `N`, we slide a window of 4 bases from `i = 0 .. N-4` and count which 4-mer appears (e.g., `ACGT`, `TTTT`, etc.).

Each 4-mer is mapped to an index `0..255` using base-4 encoding:

- `A=0, C=1, G=2, T=3`
- `index = b0*64 + b1*16 + b2*4 + b3`

---

## Tech used

- **C (C99)**
- **OpenMP** (`#pragma omp ...`)
- **Makefiles** provided per problem folder
- Outputs: CSV files (one value per line for 256 tetranucleotides)

---

## Repository structure

- `Problem_2/`
  - `compute_average_TF_Exp1_critical.c` — parallel per-gene, combines results using an OpenMP **critical section**
  - `compute_average_TF_Exp1_atomic.c` — parallel per-gene, combines results using OpenMP **atomic**
  - `compute_average_TF_Exp1_locks.c` — parallel per-gene, combines results using an array of OpenMP **locks** (one per tetranucleotide bin)
  - `compute_average_TF_Exp2_schedule.c` — parallel per-gene with OpenMP **schedule(guided)**
  - `Makefile`
- `Problem_3/`
  - `compute_median_TF_Exp1_baseline.c` — parallelizes **per-gene** TF computation; median computation is sequential
  - `compute_median_TF_Exp2_mapreduce.c` — “map-reduce” style: parallel per-gene TF computation + parallel per-tetranucleotide median computation
  - `Makefile`

---

## Build instructions

### Requirements
- GCC/Clang with **OpenMP** support
  - On many Linux environments: `gcc` works out of the box
  - On macOS, you may need a Homebrew LLVM toolchain for OpenMP

### Build Problem 2
```bash
cd Problem_2
make
```

This produces executables like:
- `compute_average_TF_Exp1_critical`
- `compute_average_TF_Exp1_atomic`
- `compute_average_TF_Exp1_locks`
- `compute_average_TF_Exp2_schedule`

### Build Problem 3
```bash
cd ../Problem_3
make
```

This produces:
- `compute_median_TF_Exp1_baseline`
- `compute_median_TF_Exp2_mapreduce`

---

## Run instructions

All programs follow this CLI pattern:

```bash
./<executable> <input.fna> <output.csv> <time.csv> <threads>
```

### Example (Problem 2 — average TF)
```bash
cd Problem_2
./compute_average_TF_Exp1_atomic in.fna average_TF.csv runtime.csv 8
```

### Example (Problem 3 — median TF)
```bash
cd Problem_3
./compute_median_TF_Exp2_mapreduce in.fna median_TF.csv runtime.csv 8
```

---

## Output format

- `output.csv` contains **256 lines**, each a floating-point number corresponding to one tetranucleotide bin (index `0..255`).
- `time.csv` contains a single floating-point number: elapsed wall-clock time measured with `omp_get_wtime()`.

---

## Notes / design decisions (for reviewers)

- Parsing: the `.fna` reader treats lines beginning with `>` as headers and concatenates valid nucleotide characters (`A,C,G,T`) into per-gene sequences.
- Parallelism strategy in Problem 2 focuses on **synchronization tradeoffs** when accumulating into a shared `TF[256]`:
  - `critical` is simplest but can serialize heavily.
  - `atomic` reduces lock scope to individual increments.
  - `locks` provides explicit per-bin mutual exclusion.
  - `schedule(guided)` explores load balancing.
- Problem 3 explores a “map” stage (per-gene TF arrays) and a “reduce” stage (per-bin median computation).

---

## How I’d improve this (if extending beyond the class)

If I were turning this into a more production-ready bioinformatics utility, I would:
- Add input validation (gene sizes, file format edge cases) and safer memory bounds
- Remove fixed-size assumptions (`GENE_ARRAY_SIZE`, `GENE_SIZE`) in favor of dynamic growth
- Improve output interpretability (emit tetranucleotide labels like `ACGT, ...` alongside values)
- Add benchmarking scripts + plots and document performance results

---

## Author

**LacsJP27** — School project for Parallel & Distributed/Performance-oriented programming coursework.
