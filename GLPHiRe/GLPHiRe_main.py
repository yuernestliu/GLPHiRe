"""Run a single independent GLPHiRe search from the repository root."""

import argparse
import ast
from pathlib import Path
import re
import shutil

import pandas as pd

from glphire_supply import Dssp, RoseTTA, cluster, genPep
from glphire_supply.scoring import RECEPTORS, feedback_sequence, rank_candidates, reference_limits


def read_parameters(file_path):
    settings = {}
    for line in Path(file_path).read_text(encoding="utf-8-sig").splitlines():
        if line.strip() and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            key = key.strip()
            if key in settings:
                raise ValueError(f"Duplicate parameter {key}")
            settings[key] = ast.literal_eval(value.strip())
    for key in ("N_newPiptide", "N_for_docking", "max_peptide_count", "max_iterations"):
        if type(settings[key]) is not int or settings[key] < 1:
            raise ValueError(f"Expected a positive integer for {key}")
    if settings["N_putBack"] != 1:
        raise ValueError("N_putBack must be 1 for single-candidate feedback")
    if not 0 < settings["threshold"] or settings["N_for_docking"] > 110:
        raise ValueError("Invalid threshold or refinement count")
    return settings


def load_inputs(params):
    peptides, weights = genPep.readCSVtoPeptides(params["csv_file"])
    if len(peptides) != len(set(peptides)) or min(map(len, peptides)) < 28:
        raise ValueError("Seeds must be distinct and support alignment at residues 1–28")
    refs = pd.read_csv(params["reference_file"], dtype=str, keep_default_na=False, na_values=[""])
    if len(refs) != len(peptides) or set(refs["peptides"]) != set(peptides):
        raise ValueError("The reference panel must contain one row per seed sequence")
    counts = tuple(int(refs[r].count()) for r in RECEPTORS)
    panel = Path(params["reference_file"]).name
    expected = (7, 6, 6) if panel == "seed_scores_S1.csv" else (len(peptides),) * 3
    if counts != expected:
        raise ValueError(f"Unexpected reference coverage for {panel}: {counts}")
    limits = reference_limits(refs)
    if sorted(params["pdb_files"]) != sorted(f"{r}.pdb" for r in RECEPTORS):
        raise ValueError("Supply each of the three receptor templates once")
    for filename in params["pdb_files"]:
        with (Path("Data_input") / filename).open(encoding="ascii") as pdb:
            atoms = [s for s in pdb if s.startswith(("ATOM  ", "HETATM")) and s[12:16].strip() == "CA"]
        anchors = [int(s[22:26]) for s in atoms if s[21] == "A" and 1 <= int(s[22:26]) <= 28]
        if anchors != list(range(1, 29)) or not any(s[21] == "R" for s in atoms):
            raise ValueError(f"Check peptide and receptor chains in {filename}")
    print(f"{len(peptides)} seeds, reference panel {panel}")
    for r in RECEPTORS:
        ceiling, divisor = limits[r]
        print(f"  {r}  n={refs[r].count()}  raw <= {float(ceiling):.3f}  divisor={float(divisor):.3f}")
    return peptides, weights, refs


def run_iteration(peptides, weights, limit, params, i, name):
    pool = genPep.getPipPoolBookWithScores(peptides, weights, limitLadderonSize=limit)
    generated = genPep.genNewPips(pool, peptides, N=params["N_newPiptide"])
    groups = cluster.cluster_peptides(generated, i, name, n_clusters=10)
    candidates, flags = cluster.generate_new_peps(groups, n_per_cluster=10)
    models = Dssp.run_colabfold(candidates, flags, i, name)
    states = Dssp.predict_helicity_with_dssp(i, name)
    helicity = Dssp.analyze_dssp_results(i, name, models, states)
    selected = Dssp.create_helixpool(i, helicity, params["N_for_docking"], name)
    raw = RoseTTA.docking_score(selected, params["pdb_files"], i, name)
    return raw, helicity.set_index("ID")["helix"]


def run_search(name, parameter_file="parameters.txt"):
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", name):
        raise ValueError("Choose a run name containing letters, digits, underscores or hyphens")
    params = read_parameters(parameter_file)
    peptides, weights, refs = load_inputs(params)
    limit = max(map(len, peptides)) // 2
    root = Path("Data_output")
    output = root / f"{name}.csv"
    appendix = root / f"{name}_appendix"
    if output.exists() or appendix.exists():
        raise FileExistsError(f"Choose a fresh run name, {name} is already in use")
    appendix.mkdir(parents=True)
    for source, filename in [(parameter_file, "parameters.txt"), (params["csv_file"], "seeds.csv"),
                             (params["reference_file"], "reference.csv")]:
        shutil.copyfile(source, appendix / filename)

    hits, summaries = [], []
    for i in range(params["max_iterations"]):
        raw, helix = run_iteration(peptides, weights, limit, params, i, name)
        ranked = rank_candidates(raw, refs, params["threshold"])
        ranked.insert(0, "iteration", i)
        ranked["helix"] = ranked["ID"].map(helix)
        if ranked["helix"].isna().any():
            raise ValueError("A refinement result is missing its helicity assignment")
        ranked.to_csv(appendix / f"docking_normalize_{i}.csv", index=False)

        feedback = feedback_sequence(ranked)
        if feedback is not None:
            peptides.append(feedback)
            weights.append(90)
        hits.extend(ranked.loc[ranked["eligible"].eq(True)].to_dict("records"))
        accumulated = pd.DataFrame(hits, columns=ranked.columns)
        accumulated.sort_values("average_score", ascending=False, kind="stable").to_csv(output, index=False)

        leader = {} if ranked.empty else ranked.iloc[0].to_dict()
        summaries.append({
            "iteration": i, "prefiltered": len(ranked),
            "leader_id": leader.get("ID"), "leader_sequence": leader.get("peptides"),
            "leader_mean": leader.get("average_score"), "feedback_sequence": feedback,
            "eligible": int(ranked["eligible"].sum()), "accumulated": len(hits),
        })
        pd.DataFrame(summaries).to_csv(appendix / "iteration_summary.csv", index=False)
        print(f"Iteration {i}: {len(hits)} accumulated hits, feedback={feedback is not None}")
        if len(hits) >= params["max_peptide_count"]:
            break
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name", nargs="?", help="Unused run name, optionally ending in .csv")
    parser.add_argument("--parameters", default="parameters.txt", help="Path to a settings file")
    parser.add_argument("--check-inputs", action="store_true", help="Validate local inputs and exit")
    args = parser.parse_args()
    if args.check_inputs:
        load_inputs(read_parameters(args.parameters))
    elif not args.name:
        parser.error("supply a run name or --check-inputs")
    else:
        print("Results saved to", run_search(args.name.removesuffix(".csv"), args.parameters))


if __name__ == "__main__":
    main()
