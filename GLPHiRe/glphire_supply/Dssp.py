"""Predict free-peptide structures and rank candidates by DSSP alpha helicity."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess

import pandas as pd


def _appendix(output_filename):
    return Path("Data_output") / f"{output_filename}_appendix"


def run_colabfold_for_file(fasta_filename, peptides, fasta_files, i,
                           colabfold_results_folder, pdb_rank_folder, exe_name):
    j = fasta_files.index(fasta_filename)
    peptide_id = Path(fasta_filename).stem
    result_dir = Path(colabfold_results_folder) / f"{peptide_id}_results"
    rank_file = Path(pdb_rank_folder) / f"{peptide_id}_rank.pdb"
    if result_dir.exists() or rank_file.exists():
        raise FileExistsError(f"Existing results for {peptide_id}. Use a new output name.")
    command = [
        exe_name, "--amber", "--templates", "--num-recycle", "3",
        "--use-gpu-relax", "--model-type", "auto", str(fasta_filename), str(result_dir),
    ]
    subprocess.run(command, check=True)
    models = list(result_dir.glob(f"{peptide_id}_relaxed_rank_001*.pdb"))
    if len(models) != 1 or not models[0].is_file() or not models[0].stat().st_size:
        raise ValueError(f"Expected one nonempty relaxed rank-1 PDB for {peptide_id} in {result_dir}")
    shutil.copyfile(models[0], rank_file)
    return {peptide_id: peptides[j]}


def run_colabfold(peptides, mutation_flags, i, output_filename, exe_name="colabfold_batch"):
    if not len(peptides) or len(peptides) != len(mutation_flags):
        raise ValueError("Provide one mutation flag for each candidate peptide.")
    base = _appendix(output_filename)
    fasta_dir = base / "create_fasta"
    results = base / "colabfold_results"
    ranked = base / "pdb_rank"
    for folder in (fasta_dir, results, ranked):
        folder.mkdir(parents=True, exist_ok=True)

    files = []
    for j, (peptide, mutated) in enumerate(zip(peptides, mutation_flags)):
        peptide_id = f"peptide{i}_{j}" + ("_mutated" if mutated else "")
        path = fasta_dir / f"{peptide_id}.fasta"
        with path.open("x", encoding="ascii") as handle:
            handle.write(f">{peptide_id}\n{peptide}\n")
        files.append(path)

    # Each worker launches a separate ColabFold process in its own output directory.
    peptide_dict = {}
    with ThreadPoolExecutor(max_workers=3) as pool:
        tasks = [pool.submit(run_colabfold_for_file, path, peptides, files, i,
                             results, ranked, exe_name) for path in files]
        for task in tasks:
            peptide_dict.update(task.result())
    return peptide_dict


def predict_helicity_with_dssp(i, output_filename):
    from Bio.PDB import DSSP, PDBParser

    ranked = _appendix(output_filename) / "pdb_rank"
    parser = PDBParser(QUIET=True)
    records = []
    for path in sorted(ranked.glob(f"peptide{i}_*_rank.pdb")):
        model = parser.get_structure(path.stem, str(path))[0]
        try:
            assignments = DSSP(model, str(path))
        except Exception as exc:
            raise RuntimeError(f"DSSP failed on {path}") from exc
        if not len(assignments):
            raise ValueError(f"DSSP assigned no residues in {path}")
        for chain, residue in assignments.keys():
            aa, state, accessibility = assignments[(chain, residue)][1:4]
            records.append([path.stem, chain, residue[1], aa, state, accessibility])
    return records


def analyze_dssp_results(i, output_filename, peptide_dict, dssp_results):
    data = pd.DataFrame(dssp_results, columns=[
        "PDB ID", "Chain ID", "Residue ID", "Amino Acid", "Secondary Structure", "Accessibility",
    ])
    expected = {f"{peptide_id}_rank" for peptide_id in peptide_dict}
    observed = set(data["PDB ID"])
    if not expected or observed != expected:
        raise ValueError(f"DSSP ID mismatch in round {i}: missing {sorted(expected - observed)}, "
                         f"unexpected {sorted(observed - expected)}")
    # A peptide with no H assignments has fraction zero. The denominator is
    # the number of DSSP-assigned residues, including nonhelical states.
    fractions = data["Secondary Structure"].eq("H").groupby(data["PDB ID"]).mean()
    ranked = pd.DataFrame([
        (pid, seq, fractions[f"{pid}_rank"]) for pid, seq in peptide_dict.items()
    ], columns=["ID", "peptides", "helix"]).sort_values("helix", ascending=False, kind="stable")
    ranked.to_csv(_appendix(output_filename) / f"dssp_helix_{i}.csv", index=False)
    return ranked


def create_helixpool(i, helix_data_sorted, N_for_docking, output_filename):
    ranked = helix_data_sorted
    if not 0 < N_for_docking <= len(ranked):
        raise ValueError(f"Cannot select {N_for_docking} candidates from {len(ranked)} structures")
    if not ranked["ID"].is_unique or not ranked["helix"].between(0, 1).all():
        raise ValueError("Invalid helicity values or duplicate peptide IDs")
    cutoff = ranked["helix"].nlargest(N_for_docking).iloc[-1]
    above = ranked[ranked["helix"] > cutoff]
    tied = ranked[ranked["helix"] == cutoff]
    needed = N_for_docking - len(above)
    if len(tied) > needed:
        tied = tied.sample(n=needed)
    selected = pd.concat([above, tied])
    selected.to_csv(_appendix(output_filename) / f"helixpool_{i}.csv", index=False)
    return dict(zip(selected["ID"], selected["peptides"]))
