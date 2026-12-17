# GLPHiRe

GLPHiRe is a peptide design tool for **GLP-1R, GCGR and GIPR**. It identifies shared sequence fragments in nine known agonists, recombines them into new peptides and ranks candidates by predicted helicity and Rosetta refinement scores across all three receptors.

[Run GLPHiRe](#run-glphire) · [Explore the MD files](#molecular-dynamics-files) · [Open an example simulation](./MD/GLP1R/p21/rep2/)

[![Figure 1. Panel A traces peptide generation, structural screening, cell assays and feedback. Panel B connects nine seed sequences to shared fragments and individual residues.](./workflow.png)](./workflow.png)

**Figure 1. GLPHiRe workflow and sequence decomposition.** **(A)** Peptide generation, computational screening and experimental validation. **(B)** The laddergraph shows how the nine seed peptides share sequence fragments (ladderons) and amino acid residues.

## Study overview

We used ColabFold and DSSP to estimate peptide helicity and Rosetta FlexPepDock to refine peptide–receptor complexes. We then screened 49 candidates in 100 ns molecular dynamics (MD) simulations. MM/GBSA scores, sequence diversity and hydropathy guided the selection of peptides for synthesis.

We tested eight peptides in two rounds of cell-based cAMP assays. The first round guided selection for the second. Concentration–response assays confirmed that **p21, p25 and p31 activated all three receptors**, with lower potency at GIPR than at GLP-1R or GCGR. We then used 1 µs simulations to examine how these peptides interacted with each receptor over time.

## Repository guide

| Location | What it contains |
| --- | --- |
| [GLPHiRe/](./GLPHiRe/) | Python code for sequence generation, structural screening and iterative selection. See the [setup and scoring guide](./GLPHiRe/README.md). |
| [GLP1.csv](./GLPHiRe/GLP1.csv) and [docking_scores_origin.csv](./GLPHiRe/docking_scores_origin.csv) | The nine seed sequences, their sampling weights and the receptor reference scores from Table S1. |
| [Data_input/](./GLPHiRe/Data_input/) | Structural templates for GLP-1R (7VBH), GCGR (7V35) and GIPR (7FIN). |
| [parameters.txt](./GLPHiRe/parameters.txt) and [glphire_supply/](./GLPHiRe/glphire_supply/) | Search settings and the Python modules that implement each step. |
| [MD/](./MD/) | GROMACS inputs, settings and coordinate snapshots from selected 1 µs simulations. See the [MD guide](./MD/README.md). |

## Run GLPHiRe

To get the code and templates without downloading the MD files, use Git sparse checkout.

```bash
git clone --filter=blob:none --sparse https://github.com/yuernestliu/GLPHiRe.git glphire-study
cd glphire-study
git sparse-checkout set GLPHiRe
```

From the repository root, enter the code directory and check the inputs. These checks require Python 3.10 or later, NumPy and pandas.

```bash
cd GLPHiRe
python GLPHiRe_main.py --check-inputs
python -m unittest discover -s tests
```

For a full search, follow the [Linux setup instructions](./GLPHiRe/README.md#setup) and choose a new run name.

```bash
python GLPHiRe_main.py run1 --parameters parameters.txt
```

The program saves qualifying candidates to `Data_output/run1.csv` and intermediate results to `Data_output/run1_appendix/`. Use [collect_leaders.py](./GLPHiRe/collect_leaders.py) to combine iteration leaders across independent runs. MD simulations and cell assays are separate steps in the study.

## Molecular dynamics files

The study followed three peptides across three receptors, with three replicates per complex. Available files are organized by receptor ([GLP-1R](./MD/GLP1R/), [GCGR](./MD/GCGR/) or [GIPR](./MD/GIPR/)), peptide (`p21`, `p25` or `p31`) and replicate (`rep1`, `rep2` or `rep3`).

For example, [MD/GLP1R/p21/rep2/](./MD/GLP1R/p21/rep2/) contains the second replicate of p21 bound to GLP-1R.

| File | Purpose |
| --- | --- |
| `step7_production.tpr` | Compiled GROMACS run input. Use this file to check the exact settings for a replicate. |
| `step7_production.mdp` and `step7_inputrec.txt` | Production parameters and a readable summary of the run settings. |
| `step7_initial.gro` and `step7_production.gro` | Full-system coordinates at the start and end of production. |
| `step6.6_equilibration.gro` and `index.ndx` | Coordinates after equilibration and atom groups for the simulation. |
| `step7_processed.top` and `step7_mdout.mdp` | Preprocessed topology and parameter output, where available. |

To inspect a replicate with GROMACS, run the following command from its directory.

```bash
gmx dump -s step7_production.tpr
```

The coordinate files contain individual snapshots. Full trajectories are not included.
