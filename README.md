# GLPHiRe

**GLPHiRe** means **GLP-peptide Hierarchical Reconstructor**.

GLPHiRe is a peptide design and screening pipeline for GLP-1-like peptides.  
It starts from seed peptides, generates new candidates, filters them by predicted helicity, docks them to three receptors, and feeds the best peptides back into the next round.

Current receptor targets:

- GLP-1R
- GIPR
- GCGR

> Note: `RoseTTA.py` currently uses **Rosetta FlexPepDock**, not RoseTTAFold.

---

## Workflow

![work](./workflow.png)

---

## Main features

- Generates new peptides from seed peptide fragments.
- Keeps sequence diversity by clustering generated peptides.
- Adds light random mutation for local sequence search.
- Predicts peptide structures with ColabFold.
- Computes alpha-helical fraction with DSSP.
- Docks peptides to GLP-1R, GIPR, and GCGR with Rosetta FlexPepDock.
- Reuses top-scoring peptides in the next design round.

---

## Repository structure

```text
GLPHiRe/
├── GLPHiRe_main.py
├── parameters.txt
├── GLP1.csv
├── docking_scores_origin.csv
├── Data_input/
│   ├── GCGR_7V35.pdb
│   ├── GIPR_7FIN.pdb
│   └── GLP1R_7VBH.pdb
└── glphire_supply/
    ├── ladderpath.py
    ├── genPep.py
    ├── cluster.py
    ├── Dssp.py
    └── RoseTTA.py
```

| File or folder | Use |
|---|---|
| `GLPHiRe_main.py` | Main entry point |
| `parameters.txt` | Run settings |
| `GLP1.csv` | Seed peptide file |
| `docking_scores_origin.csv` | Reference docking scores for normalization |
| `Data_input/` | Receptor PDB files |
| `glphire_supply/` | Python modules used by the pipeline |

---

## Requirements

Recommended system:

- Linux
- Python 3.10
- Conda or Mamba
- Multi-core CPU
- NVIDIA GPU for ColabFold is recommended

Required external tools:

- ColabFold / LocalColabFold
- Rosetta with FlexPepDock
- Clustal Omega
- DSSP
- MDAnalysis
- Biopython
- pandas
- scikit-learn
- graphviz

---

## Installation

### 1. Create a Python environment

```bash
conda create -n GLPHiRe python=3.10
conda activate GLPHiRe
```

### 2. Install Python and bioinformatics packages

```bash
mamba install -c conda-forge pandas scikit-learn graphviz python-graphviz biopython mdanalysis
mamba install -c bioconda clustalo
mamba install -c ostrokach dssp
```

Optional:

```bash
mamba install -c conda-forge pymol-open-source
```

### 3. Install LocalColabFold

```bash
git clone https://github.com/YoshitakaMo/localcolabfold.git
cd localcolabfold
./install_colabbatch_linux.sh
```

Add `colabfold_batch` to your `PATH`. Example:

```bash
export PATH=$PATH:/your/path/localcolabfold/localcolabfold/colabfold-conda/bin
```

### 4. Install Rosetta

Download Rosetta from Rosetta Commons and install it on your machine.

After installation, add Rosetta binaries to your `PATH`. Example:

```bash
export PATH=$PATH:/your/path/rosetta.binary.linux.release-371/main/source/bin
```

Important: the current `glphire_supply/RoseTTA.py` contains a hard-coded Rosetta database path.  
Before running GLPHiRe, edit this path in `RoseTTA.py`:

```text
/path/to/rosetta.binary.linux.release-371/main/database
```

---

## Check installation

Run these commands before using GLPHiRe:

```bash
which colabfold_batch
which clustalo
which FlexPepDocking.default.linuxgccrelease
which extract_pdbs.linuxgccrelease
which mkdssp || which dssp
```

Check Python packages:

```bash
python - <<'PY'
import pandas
import sklearn
import Bio
import MDAnalysis
print("Python packages OK")
PY
```

---

## Input files

### 1. Seed peptide file

Default file:

```text
GLP1.csv
```

Required columns:

| Column | Meaning |
|---|---|
| `Peptides` | Amino acid sequence |
| `Score` | User-defined prior score used during peptide generation |

Example:

```csv
Peptides,Score
HAEGTFTSDVSSYLEGQAAKEFIAWLVKGR,100
HSQGTFTSDYSKYLDEQAAKEFIAWLMNT,125
HAQGTFTSDKSKYLDERAAQDFVQWLLD,150
```

### 2. Receptor PDB files

Place receptor PDB files in:

```text
Data_input/
```

Default receptor files:

```text
GCGR_7V35.pdb
GIPR_7FIN.pdb
GLP1R_7VBH.pdb
```

### 3. Reference docking score file

Default file:

```text
docking_scores_origin.csv
```

This file is used to normalize docking scores.

---

## PDB file requirements

The current docking code assumes:

- the template peptide ligand is `segid A`;
- the receptor is `segid R`;
- residues `1:28` are used for C-alpha alignment.

If you use different PDB files, check these fields first.  
If the atom selection is wrong, docking will fail or produce empty structures.

---

## Configuration

Edit:

```text
parameters.txt
```

Example:

```python
csv_file = 'GLP1.csv'
pdb_files = ['GCGR_7V35.pdb', 'GIPR_7FIN.pdb', 'GLP1R_7VBH.pdb']

N_newPiptide = 100
N_for_docking = 2
N_putBack = 1

max_peptide_count = 2
max_iterations = 5
threshold = 0.8
```

| Parameter | Meaning |
|---|---|
| `csv_file` | Seed peptide file |
| `pdb_files` | Receptor PDB files in `Data_input/` |
| `N_newPiptide` | Number of new peptides generated per round |
| `N_for_docking` | Number of peptides selected for docking per round |
| `N_putBack` | Number of top peptides returned to the seed pool |
| `max_peptide_count` | Stop when this many peptides pass the threshold |
| `max_iterations` | Maximum number of design rounds |
| `threshold` | Keep peptides with `average_score >= threshold` |

> Keep the spelling `N_newPiptide` unless you also update the source code.

---

## Run GLPHiRe

From the project root:

```bash
python3 GLPHiRe_main.py test.csv
```

Here, `test.csv` is the output name, not the input file.  
The input seed file is set by `csv_file` in `parameters.txt`.

---

## Output files

The main output is:

```text
Data_output/test.csv
```

Detailed files are saved in:

```text
Data_output/test_appendix/
```

Typical output structure:

```text
Data_output/
├── test.csv
└── test_appendix/
    ├── cluster_result/
    ├── create_fasta/
    ├── colabfold_results/
    ├── pdb_rank/
    ├── RoseTTA_data/
    ├── peptides_clusters_0.csv
    ├── dssp_helix_0.csv
    ├── helixpool_0.csv
    ├── docking_scores_0.csv
    └── docking_normalize_0.csv
```

| Output | Meaning |
|---|---|
| `test.csv` | Final selected peptides |
| `peptides_clusters_{i}.csv` | Clustering result for round `i` |
| `dssp_helix_{i}.csv` | DSSP alpha-helical fraction |
| `helixpool_{i}.csv` | Peptides selected for docking |
| `docking_scores_{i}.csv` | Raw Rosetta docking scores |
| `docking_normalize_{i}.csv` | Normalized docking scores |
| `RoseTTA_data/` | Rosetta docking folders |


---

## Citation

If you use GLPHiRe in your research, please cite the related paper or repository.

```bibtex
@software{GLPHiRe,
  title  = {GLPHiRe: GLP-peptide Hierarchical Reconstructor},
  author = {Liu, X. and contributors},
  year   = {2026},
  url    = {https://github.com/yuernestliu/GLPHiRe}
}
```

---

## License

This project is released under the Apache License 2.0.  
See `LICENSE` for details.
