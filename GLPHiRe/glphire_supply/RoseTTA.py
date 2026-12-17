"""Template-guided peptide–receptor refinement with Rosetta FlexPepDock."""

from concurrent.futures import ThreadPoolExecutor
import math
import os
from pathlib import Path
import shutil
import subprocess

import pandas as pd

N_MODELS = 100


def prepare_files(peptide_id, receptor_file, output_folder):
    receptor = Path(receptor_file)
    root = Path(output_folder)
    peptide = root / "pdb_rank" / f"{peptide_id}_rank.pdb"
    target = root / "RoseTTA_data" / f"{peptide_id}_{receptor.stem}"
    # Isolate each peptide–receptor pair in its own output directory.
    target.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(peptide, target / peptide.name)
    shutil.copyfile(peptide, target / "A.pdb")
    shutil.copyfile(receptor, target / receptor.name)
    return target


def align_files(target_folder):
    target = Path(target_folder)
    receptor_name = "_".join(target.name.split("_")[-2:])
    align_peptide_with_receptor(target / "A.pdb", target / f"{receptor_name}.pdb", target)


def dock_files(target_folder):
    run_rosetta_docking(target_folder)


def align_peptide_with_receptor(peptide_pdb, receptor_pdb, output_folder):
    import MDAnalysis as mda
    from MDAnalysis.analysis import align

    template = mda.Universe(str(receptor_pdb))
    candidate = mda.Universe(str(peptide_pdb))
    selection = "name CA and segid A and resid 1:28"
    for structure, path in [(template, receptor_pdb), (candidate, peptide_pdb)]:
        if list(structure.select_atoms(selection).resids) != list(range(1, 29)):
            raise ValueError(f"Expected one chain A C-alpha for each residue 1–28 in {path}")
    receptor = template.select_atoms("segid R")
    if not len(receptor):
        raise ValueError(f"Missing receptor chain R in {receptor_pdb}")
    align.AlignTraj(candidate, template, select=selection, in_memory=True).run()
    aligned = Path(output_folder) / "protein2_aligned.pdb"
    with mda.Writer(str(aligned), candidate.atoms.n_atoms) as writer:
        writer.write(candidate.atoms)
    combined = mda.Merge(receptor, candidate.atoms)
    with mda.Writer(str(Path(output_folder) / "combined_protein.pdb"), combined.atoms.n_atoms) as writer:
        writer.write(combined.atoms)


def _rosetta_tool(name):
    directory = os.environ.get("ROSETTA_BIN")
    if directory:
        return str(Path(directory).expanduser().resolve() / name)
    return name


def run_rosetta_docking(target_folder="."):
    directory = Path(target_folder).resolve()
    flex = _rosetta_tool("FlexPepDocking.default.linuxgccrelease")
    extract = _rosetta_tool("extract_pdbs.linuxgccrelease")
    database = os.environ.get("ROSETTA_DATABASE")
    db_args = ["-database", str(Path(database).expanduser().resolve())] if database else []
    complex_pdb = "combined_protein.pdb"
    packed = "combined_protein_0001.pdb"
    silent = "decoys.silent"

    def require_file(name):
        path = directory / name
        if not path.is_file() or not path.stat().st_size:
            raise FileNotFoundError(f"Missing or empty file: {path}")

    require_file(complex_pdb)
    subprocess.run([flex, *db_args, "-s", complex_pdb, "-native", complex_pdb,
                    "-flexpep_prepack", "-ex1", "-ex2aro"], cwd=directory, check=True)
    require_file(packed)
    subprocess.run([flex, *db_args, "-s", packed, "-native", complex_pdb,
                    "-out:file:silent", silent, "-out:file:silent_struct_type", "binary",
                    "-pep_refine", "-ex1", "-ex2aro", "-use_input_sc", "-nstruct", str(N_MODELS)],
                   cwd=directory, check=True)
    require_file(silent)
    subprocess.run([extract, *db_args, "-in:file:silent", silent,
                    "-in:file:silent_struct_type", "binary"], cwd=directory, check=True)


def _model_total(path):
    """Read an extracted silent-file score or a labeled whole-pose energy total."""
    scores = []
    pose_totals = []
    total_column = None
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith(("score ", "score\t", "#BEGIN_POSE_ENERGIES_TABLE",
                                    "#END_POSE_ENERGIES_TABLE", "label ", "pose ")):
                continue
            fields = line.split()
            if fields[0] == "score" and len(fields) == 2:
                scores.append(fields[1])
            elif fields[0] == "label" and "total" in fields:
                total_column = fields.index("total")
            elif fields[0] == "pose" and total_column is not None:
                if len(fields) <= total_column:
                    raise ValueError(f"Truncated pose energy record in {path}")
                pose_totals.append(fields[total_column])
            elif fields[0].startswith("#"):
                total_column = None
    # Prefer the explicit score field when both PDB formats are present.
    values = scores or pose_totals
    if len(values) != 1:
        raise ValueError(f"Expected one whole-complex score in {path}, found {len(values)}")
    try:
        total = float(values[0])
    except ValueError as exc:
        raise ValueError(f"Invalid whole-complex score in {path}: {values[0]}") from exc
    if not math.isfinite(total):
        raise ValueError(f"Non-finite whole-complex score in {path}")
    return total


def extract_scores_from_pdbs(output_folder):
    models = sorted(Path(output_folder).glob("combined_protein_0001_*.pdb"))
    if len(models) != N_MODELS:
        raise ValueError(f"Expected {N_MODELS} refined PDBs in {output_folder}, found {len(models)}")
    return min(_model_total(path) for path in models)


def docking_score(helixpool, pdb_files, i, output_filename):
    root = Path("Data_output") / f"{output_filename}_appendix"
    templates = [Path("Data_input") / name for name in pdb_files]
    if not helixpool or not templates:
        raise ValueError("Refinement requires peptides and receptor templates.")
    targets = {}
    for receptor in templates:
        for pid in helixpool:
            target = prepare_files(pid, receptor, root)
            align_peptide_with_receptor(target / "A.pdb", target / receptor.name, target)
            targets[pid, receptor.stem] = target

    # External tools run in their own directories, including on worker reuse.
    with ThreadPoolExecutor(max_workers=36) as pool:
        tasks = {pool.submit(dock_files, path): path for path in targets.values()}
        for task, path in tasks.items():
            try:
                task.result()
            except Exception as exc:
                raise RuntimeError(f"FlexPepDock failed in {path}") from exc

    rows = []
    for pid, peptide in helixpool.items():
        record = {"ID": pid, "peptides": peptide}
        for receptor in templates:
            record[receptor.stem] = extract_scores_from_pdbs(targets[pid, receptor.stem])
        rows.append(record)
    result = pd.DataFrame(rows)
    result.to_csv(root / f"docking_scores_{i}.csv", index=False)
    return result
