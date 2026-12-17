# msa-benchmark

Benchmark of multiple sequence alignment tools (ClustalW, Clustal Omega, MUSCLE5, MAFFT, and our own
center-star implementation) on the 220
HOMSTRAD families with at least 3 sequences, using the HOMSTRAD release packaged in the
[ARIES repository](https://github.com/Singh-Lab/ARIES)[1].

## Setup

```bash
conda create -n msa -c conda-forge -c bioconda python=3.11 \
  clustalw clustalo "muscle>=5" mafft \
  biopython numpy pandas scipy matplotlib seaborn tqdm psutil
conda activate msa

# HOMSTRAD data, expected next to this repo (../ARIES)
git clone --depth 1 https://github.com/Singh-Lab/ARIES.git ../ARIES
```

Tool versions used: ClustalW 2.1, Clustal Omega 1.2.4, MUSCLE 5.3, MAFFT 7.526
(also written to `results/tool_versions.txt` on each run).

## 1. Prepare the data

```bash
python src/prep.py
```

Writes cleaned FASTA files to `data/inputs/` (unaligned) and `data/refs/` (reference alignments),
plus `data/id_map.csv` and `data/family_stats.csv`.

## 2. Run the MSA methods

All methods, all families (sequential, single-threaded, 600 s timeout per run):

```bash
mkdir -p logs
nohup python src/run_tools.py > logs/run_tools.log 2>&1 &
```

One method at a time:

```bash
python src/run_tools.py --methods clustalw
python src/run_tools.py --methods clustalo
python src/run_tools.py --methods muscle5
python src/run_tools.py --methods mafft
python src/run_tools.py --methods center_star
```

Other options:

```bash
python src/run_tools.py --families ADF ANK glob     # a subset of families
python src/run_tools.py --workers 4                 # run in parallel (runtimes less comparable)
python src/run_tools.py --timeout 300               # per-run timeout in seconds
```

Runs whose output already exists are skipped, so the script can be restarted after an interruption.
To redo a method, delete `results/alignments/<method>/` first.

Outputs:
- `results/alignments/<method>/<family>.fa`: aligned FASTA
- `results/runs.csv`: `family, method, runtime_s, peak_mem_mb, returncode, status`
  (`status` is `ok`, `invalid`, `failed` or `timeout`)

### Underlying commands

`run_tools.py` runs each tool in a fresh temporary directory on a copy of the input (`in.fa`), so
scratch files such as ClustalW's `.dnd` guide tree never land in `data/`. The equivalent commands for
a single family are:

```bash
# ClustalW
clustalw -INFILE=in.fa -OUTFILE=out.fa -OUTPUT=FASTA -QUIET

# Clustal Omega
clustalo -i in.fa -o out.fa --outfmt=fasta --force --threads=1

# MUSCLE5
muscle -align in.fa -output out.fa -threads 1

# MAFFT
mafft --auto --thread 1 in.fa > out.fa

# Center-star (src/center_star.py)
python src/center_star.py in.fa out.fa
```

Center-star is Gusfield's (1993) method: the sequence with the highest summed pairwise score becomes
the center, every other sequence is aligned to it (Biopython `PairwiseAligner`, global, BLOSUM62, gap
open -10, extend -0.5, free end gaps), and the pairwise alignments are merged with "once a gap, always
a gap". Its runtime includes starting Python and importing Biopython (about 0.25 s per family).

Runtime is wall-clock time around each call. Peak memory is the larger of GNU time's `%M` and a
psutil poll (every 0.01 s) of the process tree.

T-Coffee is not included: the Bioconda build aborts when its process ID exceeds a compiled-in limit
(260000), which happens on hosts with a large `pid_max`.

## 3. Score alignments

```bash
python -m pytest -q                 # unit tests for the scorer and center-star (tests/)
python src/score.py score-all       # all methods in results/alignments/
python src/score.py score-all --methods center_star
```

Writes `results/scores.csv` with columns `family, method, sp, tc, modeler`. With `--methods`, only
those methods' rows are replaced; rows for other methods are kept. Sequences are matched by
ID (never by row order); `-` and `.` are gaps; residues are compared case-insensitively.

- **SP** (sum-of-pairs, recall): residue pairs aligned in both reference and prediction / pairs
  aligned in the reference.
- **Modeler** (precision): shared pairs / pairs aligned in the prediction.
- **TC** (total column): reference columns with >= 2 residues reproduced exactly as a column in the
  prediction / all such reference columns.

## 4. Explore the data

`notebooks/01_data_exploration.ipynb` (kernel "Python (msa)") summarizes the families and saves the
dataset figures to `figures/`.

## 5. BAliBASE 3 (larger families)

The 218 BAliBASE 3 reference sets (4-142 sequences) from `../ARIES/datasets/BAliBASE` use the same
scripts with `--dataset balibase`; the default (`homstrad`) is unchanged.

```bash
python src/prep_balibase.py                                   # -> data/balibase/{inputs,refs}, set_stats.csv, id_map.csv
mkdir -p logs
nohup python src/run_tools.py --dataset balibase --timeout 1200 > logs/run_balibase.log 2>&1 &
python src/score.py score-all --dataset balibase              # -> results/balibase/scores.csv
```

`set_stats.csv` adds the BAliBASE category (RV11, RV12, RV20, RV30, RV40, RV50, from the set name) and a
size bin (4-9, 10-24, 25-49, >=50 sequences). Alignments, `runs.csv`, `scores.csv` and
`tool_versions.txt` go to `results/balibase/`. Scores are computed over the whole reference alignment
(every sequence), not only BAliBASE's core blocks. Runtimes are single runs.
