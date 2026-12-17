# GLPHiRe

GLPHiRe generates peptide sequences from nine incretin agonist backbones and ranks candidates for GLP-1R, GCGR and GIPR. This package covers sequence generation and structural screening. Molecular dynamics files are distributed separately.

## Workflow

| Stage | Method |
| --- | --- |
| Seed library | `GLP1.csv` contains nine sequences of up to 30 residues. Single, dual and triple agonists carry weights of 100, 125 and 150, respectively. |
| Recombination | `genPep.py` and `ladderpath.py` sample fragments by source score, multiplicity and length to generate 10,000 distinct sequences per iteration. |
| Clustering | `cluster.py` applies k-means to Clustal Omega distance profiles. Each of the 10 clusters contributes 10 representatives and one sequence for mutation, giving 110 entries. |
| Helicity | `Dssp.py` retains each relaxed rank-1 ColabFold model and ranks the entries by the fraction of DSSP-assigned residues labeled H. The top 10 advance to refinement. |
| Refinement | `RoseTTA.py` aligns peptide Cα atoms 1–28 to the bound peptide in each template. After prepacking, Rosetta FlexPepDock generates 100 models per pair. The lowest whole-complex total score is retained. |
| Selection | `scoring.py` filters and ranks the candidates. `GLPHiRe_main.py` records qualifying entries and updates the seed pool. |

The seed sequences encode Aib as alanine and omit linkers, lipids and terminal caps. Recombined sequences fall within the length range of the current pool.

For a mutation input of length `L`, each position is selected independently with probability `1/L`. If none is selected, one position is drawn at random. Replacement is uniform across all 20 standard amino acids, including the original residue.

## Scoring and feedback

`docking_scores_origin.csv` contains the seed reference scores reported in Table S1.

| Receptor | Template | Seed scores | Raw score ceiling | Divisor |
| --- | --- | ---: | ---: | ---: |
| GLP-1R | 7VBH | 7 | −48.783 | 75.425 |
| GCGR | 7V35 | 6 | −217.850 | 236.072 |
| GIPR | 7FIN | 6 | −303.249 | 338.807 |

A candidate must score at or below the least favorable seed score for each receptor. For these negative scores, the normalized value is the absolute raw score divided by the largest absolute seed score for that receptor. The mean of the three ratios ranks candidates.

- Keep all entries with an unrounded mean of **0.90 or higher**.
- Return the highest-ranked qualifying sequence to the pool with weight **90**. If none qualifies, leave the pool unchanged.
- Stop after the first complete iteration that brings the total to **10 or more qualifying entries**, or after **7 iterations**.

## Setup

Use Linux and Python 3.10 or later. With NumPy and pandas installed, run the local checks from the repository root.

```bash
python GLPHiRe_main.py --check-inputs
python -m unittest discover -s tests
```

A full search also requires scikit-learn, the Python graphviz package, Biopython, MDAnalysis, Clustal Omega (`clustalo`), DSSP (`dssp` or `mkdssp`), ColabFold (`colabfold_batch`) and Rosetta. The study used ColabFold v1.5.1 with AMBER relaxation, templates, three recycles, GPU relaxation and automatic model selection.

Place `FlexPepDocking.default.linuxgccrelease` and `extract_pdbs.linuxgccrelease` on `PATH` or set `ROSETTA_BIN` to their directory. Set `ROSETTA_DATABASE` if Rosetta needs an explicit database path. The pipeline can launch up to three ColabFold or 36 Rosetta jobs concurrently.

## Run and inspect results

```bash
python GLPHiRe_main.py run1 --parameters parameters.txt
```

Use a new name for each independent run. The program writes qualifying entries to `Data_output/run1.csv` and saves the settings, input tables, structures and per-iteration files under `Data_output/run1_appendix/`.

| Output | Contents |
| --- | --- |
| `peptides_clusters_{i}.csv` | Generated sequences and cluster labels |
| `dssp_helix_{i}.csv`, `helixpool_{i}.csv` | Helicity ranking and selected entries |
| `docking_scores_{i}.csv`, `docking_normalize_{i}.csv` | Raw totals and prefiltered ratios with eligibility flags |
| `iteration_summary.csv` | Iteration leader, feedback sequence and cumulative hit count |

To collect iteration leaders across independent runs with matching inputs, supply the run names and a new output directory.

```bash
python collect_leaders.py run1 run2 run3 run4 run5 run6 run7 --out Data_output/summary
```

`round_leaders.csv` lists the highest-ranked entry from each iteration with at least one candidate passing the raw score filters. `unique_leaders.csv` keeps the highest-scoring occurrence of each sequence. `unique_eligible_leaders.csv` retains only those meeting the threshold.

## Citation and license

Please cite the associated study or the [GLPHiRe repository](https://github.com/yuernestliu/GLPHiRe). The project declares the Apache License 2.0.
